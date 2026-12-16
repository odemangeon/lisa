"""Qualify and time the bounded B3a workflow on the untouched WASP-76 b inputs."""

import argparse
from contextlib import chdir
import gc
import json
from pathlib import Path
import resource
import subprocess
import sys
from time import perf_counter

from emcee.backends import HDFBackend
from emcee.moves import DEMove, DESnookerMove
import numpy as np

from lisa import Posterior
from lisa.analysis import PredictionKey, open_run
from lisa.emcee_tools import explore, resume
from lisa.sampling.execution import evaluate_theta, spawn_posterior_pool
from lisa.sampling.provenance import digest_file

from .probe_b1a_photometry import DOCS


def _peak_mib() -> float:
    """Return the process RSS high-water mark in MiB."""
    scale = 1024**2 if sys.platform == "darwin" else 1024
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / scale


def _timed(function, *args, **kwargs):
    """Report a bounded operation's result and elapsed seconds."""
    start = perf_counter()
    result = function(*args, **kwargs)
    return result, perf_counter() - start


def _fresh_resume(run: Path, blocked: list[str], steps: int) -> float:
    """Resume in a fresh process with source access denied by an audit hook."""
    command = """
import json, sys
from lisa.emcee_tools import resume
blocked = set(json.loads(sys.argv[2]))
def guard(event, args):
    if event == 'open' and str(args[0]) in blocked:
        raise PermissionError(args[0])
sys.addaudithook(guard)
resume(sys.argv[1], target_steps=int(sys.argv[3]), n_workers=2)
"""
    _, elapsed = _timed(subprocess.run, [sys.executable, "-c", command, str(run), json.dumps(blocked), str(steps)],
                        cwd=run.parent, check=True, timeout=180)
    return elapsed


def qualify(work: Path, counts: list[int]) -> dict:
    """Exercise exact restart, scientific export and bounded prediction workloads."""
    source = json.loads((DOCS / "b0_input_manifest.json").read_text())["current"]["wasp"]
    expected = json.loads((DOCS / "b0_reference.json").read_text())["cases"]["wasp"]["points"]["fit"]["named_vector"]
    config = Path(source["configuration_path"]).expanduser()
    assert digest_file(config) == source["configuration"]["sha256"]
    # The unmodified configuration estimates two prior marginals with np.random.
    np.random.seed(321)
    with chdir(config.parent):
        model, resolve_seconds = _timed(Posterior.from_config, config, backend="configured")
    theta = np.array([expected[name] for name in model.layout.names])
    fixed_score = model.with_blobs(theta)
    assert np.isfinite(fixed_score).all()
    assert fixed_score[1] == 132516.97380141309
    assert len(model.spec.splines) == 45

    options = dict(posterior=model, output_folder=work, n_walkers=2*len(theta), seed=42, store_blobs=True,
                   initialization_overrides={name: {"mu": float(value), "sigma": max(1e-8, min(1e-6, abs(value)*.001))}
                                             for name, value in zip(model.layout.names, theta, strict=True)},
                   emcee_sample_kwargs={"tune": True}, source_script=Path(__file__))
    uninterrupted, full_seconds = _timed(explore, run_name="full", n_steps=3,
                                         moves=[(DEMove(), .8), (DESnookerMove(), .2)], **options)
    split, split_seconds = _timed(explore, run_name="split", n_steps=1,
                                  moves=[(DEMove(), .8), (DESnookerMove(), .2)], **options)
    inputs = [str(config), *(path for _, path, _ in model.sources.observations)]
    resume_seconds = _fresh_resume(split.run, inputs, 3)
    reference, continued = [HDFBackend(str(result.run / "chain.h5"))
                             for result in (uninterrupted, split)]
    for name in ("get_chain", "get_log_prob", "get_blobs"):
        np.testing.assert_array_equal(getattr(reference, name)(), getattr(continued, name)())
    np.testing.assert_array_equal(reference.accepted, continued.accepted)
    for expected, actual in zip(reference.random_state, continued.random_state, strict=True):
        np.testing.assert_array_equal(actual, expected)

    # Repeat maps with an already-ready two-worker pool to isolate process startup and reuse.
    pool_start = perf_counter()
    with spawn_posterior_pool(model.spec, workers=2, mode="blobs") as pool:
        pool_ready = perf_counter() - pool_start
        vectors = [theta, theta]
        first, first_map = _timed(pool.map, evaluate_theta, vectors)
        repeated, reuse_map = _timed(pool.map, evaluate_theta, vectors)
        np.testing.assert_array_equal(first, [fixed_score, fixed_score])
        np.testing.assert_array_equal(repeated, first)
        stop_started = perf_counter()
    pool_shutdown = perf_counter() - stop_started

    run, open_seconds = _timed(open_run, split.run)
    _, read_snapshot_seconds = _timed(lambda: run.spec)
    _, build_seconds = _timed(lambda: run.posterior_model)
    selected, chain_read_seconds = _timed(run.get_posterior, discard=0)
    summary, summary_seconds = _timed(selected.summary, estimator="marginal_hdi_mean")
    comparison, comparison_seconds = _timed(run.compare_estimators, selected)
    dataset = next(p.dataset for p in run.spec.phases if not p.is_stellar)
    raw = run.observations[dataset]
    time = next(column.values for column in raw.columns if column.name == raw.time_column)
    grid = np.linspace(time.min(), time.max(), 1000)
    one, observed_seconds = _timed(run.predict, theta, datasets=[dataset], include_splines=True)
    _, astro_seconds = _timed(run.predict_astrophysical, theta, time=grid, dataset=dataset)
    np.testing.assert_array_equal(one.visit(dataset).model.mean,
                                  model.mean(theta)[list(d.name for d in run.spec.datasets).index(dataset)])

    observations = []
    for count in counts:
        # Short chains are bounded computational controls. Replacement is
        # only for measuring output scaling above their 354 recorded rows.
        draws = selected.draw_samples(count, seed=7, replace=count > selected.log_posterior.size)
        variants = [
            ("intrinsic_grid", run.predict_astrophysical,
             {"time": grid, "dataset": dataset, "components": ["intrinsic_planet_flux"]}),
            ("astrophysical_grid", run.predict_astrophysical, {"time": grid, "dataset": dataset}),
            ("observed_mean", run.predict, {"components": ["mean"]}),
            ("observed_rich", run.predict,
             {"components": ["mean", "astrophysical_observation", "cumulative_spline"]}),
        ]
        for label, fn, kwargs in variants:
            gc.collect()
            before = _peak_mib()
            batch, elapsed = _timed(fn, draws, **kwargs)
            retained = sum(value.nbytes for value in batch.values.values())
            observations.append({"n_samples": count, "type": label, "seconds": elapsed,
                                 "retained_bytes": retained, "rss_before_mib": before,
                                 "peak_rss_mib": _peak_mib()})
            if label == "observed_rich":
                single = run.predict(draws.values[-1], datasets=[dataset]).visit(dataset)
                np.testing.assert_array_equal(single.astrophysical_observation,
                                              batch.values[PredictionKey(dataset, ("astrophysical_observation",))][-1])
            del batch

    draws = selected.draw_samples(12, seed=193)
    predictions = run.predict_astrophysical(draws, time=grid, dataset=dataset, components=["intrinsic_planet_flux"])
    band = predictions.summary("intrinsic_planet_flux", credible_levels=[.68])
    assert np.all(band.credible_bands[.68][0] <= band.credible_bands[.68][1])
    representative = predictions.representative_sample("intrinsic_planet_flux")
    derived = run.derive_orbit(draws, dataset=dataset)
    analysis, export_seconds = _timed(
        run.save_analysis, "bounded_qualification", selected, summary=summary, comparison=comparison,
        predictions={"intrinsic": predictions}, derived=derived, export_predictions=True,
        settings={"prediction_mass": .68, "representative": {"method": "closest_to_mean",
                 "component": "intrinsic_planet_flux", "step": int(representative.step[0]),
                 "walker": int(representative.walker[0])}},
    )
    manifest = json.loads((analysis / "analysis.json").read_text())
    _, extra_seconds = _timed(resume, split.run, target_steps=4)
    restored = run.get_posterior(discard=manifest["selection"]["start"], stop=manifest["selection"]["stop"],
                                 thin=manifest["selection"]["thin"])
    np.testing.assert_array_equal(restored.get_chain(), selected.get_chain())
    for _, path, checksum in model.sources.observations:
        assert checksum is not None and digest_file(Path(path)) == checksum
    assert digest_file(config) == source["configuration"]["sha256"]

    return {"scientific_identity": run.scientific_identity, "dataset_count": len(run.spec.datasets),
            "auxiliary_count": len(run.spec.auxiliary), "spline_operations": len(run.spec.splines),
            "n_free": len(theta), "n_walkers": len(reference.accepted), "fixed_point_scores": fixed_score,
            "configuration_numpy_random_seed": 321, "exact_uninterrupted_vs_fresh_spawn": True, "analysis_preserved_after_extension": True,
            "resolve_and_model_seconds": resolve_seconds, "full_three_steps_seconds": full_seconds,
            "split_one_step_seconds": split_seconds, "fresh_resume_two_steps_seconds": resume_seconds,
            "pool_ready_seconds": pool_ready, "first_worker_map_seconds": first_map,
            "reused_worker_map_seconds": reuse_map, "pool_shutdown_seconds": pool_shutdown,
            "open_metadata_seconds": open_seconds, "snapshot_read_seconds": read_snapshot_seconds,
            "model_build_seconds": build_seconds, "chain_selection_seconds": chain_read_seconds,
            "summary_seconds": summary_seconds, "comparison_seconds": comparison_seconds,
            "one_visit_with_joint_splines_seconds": observed_seconds, "one_arbitrary_grid_seconds": astro_seconds,
            "export_seconds": export_seconds, "extra_serial_resume_seconds": extra_seconds,
            "session_metrics": [{k: v for k, v in event.items() if k.endswith("_seconds") or k == "committed_steps"}
                                for event in run.execution_history if event["event"] == "end"],
            "observations_npz_bytes": (run.path / "observations.npz").stat().st_size,
            "prediction_batches": observations}


def main() -> None:
    """Run on a fresh output directory and print scientific evidence as JSON."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("--counts", type=int, nargs="+", default=[100, 500, 1000])
    args = parser.parse_args()
    args.work.mkdir()
    print(json.dumps(qualify(args.work.resolve(), args.counts), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
