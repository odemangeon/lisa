"""Persist named analyses without changing their exploration or original samples."""

from collections.abc import Mapping
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING

import h5py
import numpy as np

from .predictions import PredictionBatch
from .samples import JointSamples, PosteriorSelection
from ..sampling.provenance import digest_file, software_environment
from ..sampling.run_directory import publish_directory, run_lock, safe_name, timestamp, validate_hdf
from ..sampling.snapshot import read_json, write_json

if TYPE_CHECKING:
    from .run import EstimatorComparison, ExplorationRun


_ANALYSIS_SCHEMA = "lisa.emcee-analysis/1"


def _sample_record(samples: JointSamples) -> dict:
    """Capture original draw coordinates and random-selection provenance."""
    return {"selection": asdict(samples.selection), "step": samples.step.tolist(),
            "walker": samples.walker.tolist(), "selection_seed": samples.seed}


def save_analysis(
    run: "ExplorationRun", name: str, posterior: PosteriorSelection, *,
    summary=None, comparison: "EstimatorComparison | None" = None,
    predictions: Mapping[str, PredictionBatch] | None = None, derived=None,
    tables: Mapping | None = None, figures: Mapping | None = None, settings: Mapping | None = None,
    export_predictions: bool = False, export_derived: bool = True, overwrite: bool = False,
) -> Path:
    """Write a staged, named analysis of an explicit posterior selection.

    Parameters
    ----------
    run : ExplorationRun
        Parent exploration with matching scientific and trajectory identities.
    name : str
        Name of the analysis directory under the parent run.
    posterior : PosteriorSelection
        Pinned selection, including its original committed length and bounds.
    summary, comparison : DataFrame or None, EstimatorComparison or None
        Marginal summary and estimator comparison with attached method settings.
    predictions : mapping of str to PredictionBatch, optional
        Named batches. Record component identities, grids and exact sample IDs.
    derived : xarray.Dataset or None, optional
        Sample-aligned values and provenance from derive_orbit.
    tables, figures : mappings, optional
        Additional named pandas tables and Matplotlib figures. Save figures
        as PNG without displaying or closing them.
    settings : mapping or None, optional
        Extra JSON-compatible provenance, including arbitrary user functions,
        prediction-band settings, representative targets/weights or analysis
        script locations where applicable.
    export_predictions, export_derived : bool, optional
        Include potentially large prediction arrays and derived values.
    overwrite : bool, optional
        Replace only the named analysis after successful staging.

    Returns
    -------
    pathlib.Path
        Directory containing the analysis manifest and requested exports.
    """
    run._require_selection(posterior)
    name = safe_name(name)
    if any(type(flag) is not bool for flag in (export_predictions, export_derived, overwrite)):
        raise ValueError("Analysis export and overwrite options must be Boolean.")
    prediction_records = {}
    selected = posterior.selection
    if predictions is not None:
        for label, batch in predictions.items():
            safe_name(label)
            run._require_selection(batch.samples)
            if batch.samples.selection != selected:
                raise ValueError("Exported prediction draws must belong to the pinned posterior selection.")
            prediction_records[label] = {"samples": _sample_record(batch.samples),
                                         "time_days": {key: value.tolist() for key, value in batch.time.items()},
                                         "components": [{"dataset": key.dataset, "component": list(key.component)}
                                                        for key in batch.values]}
    derived_record = None
    if derived is not None:
        step, walker = derived.step.to_numpy(), derived.walker.to_numpy()
        if (derived.attrs.get("parent_selection") != asdict(selected)
                or not np.isin(step, posterior.steps).all() or np.any(walker < 0)
                or np.any(walker >= posterior.chain.shape[1])):
            raise ValueError("Derived samples must be aligned with the pinned posterior selection.")
        derived_record = {"step": step.tolist(), "walker": walker.tolist(), "settings": dict(derived.attrs),
                          "units": {name: variable.attrs["unit"] for name, variable in derived.data_vars.items()}}
    root = run.path / "analyses"
    destination = root / name
    with run_lock(run.path, purpose="save analysis"):
        with h5py.File(run.path / "chain.h5", "r") as handle:
            current = validate_hdf(handle["mcmc"], run._record)
        if current < selected.committed_steps:
            raise ValueError("The exploration has fewer committed steps than this analysis selection.")
        if root.is_symlink() or destination.is_symlink():
            raise ValueError("Analysis directories may not be symlinks.")
        if destination.exists():
            if not overwrite:
                raise FileExistsError(destination)
            previous = read_json(destination / "analysis.json")
            if previous.get("schema") != _ANALYSIS_SCHEMA or previous.get("run_id") != run.run_id:
                raise ValueError("Overwrite requires a managed analysis of this exploration.")
        root.mkdir(exist_ok=True)
        with TemporaryDirectory(prefix=f".{name}.stage-", dir=root) as temporary:
            stage = Path(temporary) / "new"
            stage.mkdir()
            results = dict(tables or {})
            if set(results) & {"parameter_summary", "estimator_comparison", "parameter_estimates", "derived_parameters"}:
                raise ValueError("Custom table names conflict with standard analysis exports.")
            if summary is not None:
                results["parameter_summary"] = summary
            if comparison is not None:
                results.update(estimator_comparison=comparison.scores, parameter_estimates=comparison.estimates)
            if derived is not None and export_derived:
                results["derived_parameters"] = derived.to_dataframe()
            for label, table in results.items():
                table.to_csv(stage / f"{safe_name(label)}.tsv", sep="\t")
            if figures:
                folder = stage / "figures"
                folder.mkdir()
                for label, figure in figures.items():
                    figure.savefig(folder / f"{safe_name(label)}.png", bbox_inches="tight")
            if export_predictions and predictions is not None:
                for label, batch in predictions.items():
                    path = stage / f"prediction_{label}.npz"
                    with path.open("xb") as stream:
                        np.savez_compressed(stream, **{f"component_{i}": value
                                                       for i, value in enumerate(batch.values.values())})
                    prediction_records[label]["arrays"] = path.name
            record = {"schema": _ANALYSIS_SCHEMA, "created_utc": timestamp(), "run_id": run.run_id,
                      "scientific_identity": run.scientific_identity, "selection": asdict(selected),
                      "committed_steps_at_export": current, "summary_settings": None if summary is None else summary.attrs,
                      "comparison_settings": None if comparison is None else comparison.settings,
                      "predictions": prediction_records, "derived": derived_record, "settings": dict(settings or {}),
                      "software": software_environment(),
                      "files": {p.relative_to(stage).as_posix(): digest_file(p) for p in sorted(stage.rglob("*"))
                                if p.is_file()}}
            write_json(stage / "analysis.json", record)
            publish_directory(stage, destination, overwrite=overwrite)
    return destination
