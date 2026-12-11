"""Characterize legacy prior draws and configured EulerCam initialization inputs.

Run the module as a standalone investigation. The diagnostic probes use the
existing public pathways and never run an emcee chain or change production
prior definitions.
"""

import importlib
import json
from math import log
from unittest.mock import patch

from emcee.ensemble import walkers_independent
from loguru import logger
import numpy as np
from scipy.special import ndtr

from lisa import Posterior
from lisa.emcee_tools.emcee_tools import generate_random_init_pos
from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.posterior.core.prior.prior_function import NormalPrior, SupInfprior, UniformPrior
from lisa.posterior.core.resolve_run import resolve_run

from .euler_cam import nominal_points, open_euler_cam
from .euler_cam_independent import independent_points, open_euler_cam_independent
from .legacy_probes import legacy_probes
from .legacy_reference import HERE, environment, open_reference


SEED = 2506
ENSEMBLE_SEED = 2526
DRAW_COUNTS = (1, 2, 64)
LAW_DRAWS = 16384
POSTERIOR_DRAWS = 512


def outcome(function, *args, **kwargs) -> dict:
    """Describe the result or public ValueError of a legacy draw call."""
    np.random.seed(SEED)
    try:
        result = function(*args, **kwargs)
    except ValueError as exc:
        return {"error": type(exc).__name__, "message": str(exc)}
    if isinstance(result, dict):
        return {"type": "dict", "entries": {key: outcome_value(value) for key, value in result.items()}}
    return outcome_value(result)


def outcome_value(value: object) -> dict:
    """Describe type, shape and dtype while preserving scalar/array distinctions."""
    return {"type": type(value).__name__, "shape": list(np.shape(value)),
            "dtype": str(value.dtype) if hasattr(value, "dtype") else None}


def legacy_shapes(engine: Posterior, subsets: dict[str, list[str]]) -> dict:
    """Probe default and named shapes, then compare array rows with dictionary values.

    A repeated random seed with the same requested order checks assembly at
    identical physical draws. Numerical arrays use their legacy coordinate
    order, which can differ from dictionary insertion order.
    """
    draw = engine.model.get_initial_values
    metadata = []
    for param in engine.model.get_list_params(main=True, recursive=True, no_duplicate=False):
        name_args = {"include_prefix": True, "recursive": True}
        metadata.append({"name": param.get_name(**name_args, force_no_duplicate=True),
                         "canonical_name": param.get_name(**name_args), "free": param.free, "unit": param.unit,
                         "fixed_or_initial_value": param.value, "prior": param.prior_info})
    default_order = [param.get_name(include_prefix=True, recursive=True)
                     for param in engine.model.get_list_params(main=True, free=True, recursive=True,
                                                               no_duplicate=True)]
    report = {"metadata": metadata, "default_parameter_order": default_order, "requests": {}}
    for label, names in {"default": None, **subsets}.items():
        by_count = {}
        for count in DRAW_COUNTS:
            by_count[str(count)] = {
                "numerical": outcome(draw, names, count),
                "dictionary": outcome(draw, names, count, output_dico=True),
            }
            if "error" not in by_count[str(count)]["numerical"]:
                np.random.seed(SEED)
                numerical = draw(names, count)
                np.random.seed(SEED)
                by_name = draw(names, count, output_dico=True)
                order = default_order if names is None else names
                np.testing.assert_array_equal(numerical, np.array([by_name[name] for name in order]))
        report["requests"][label] = {"requested": names, "counts": by_count}
    return report


def helios_law(engine: Posterior, options: dict, order: list[str]) -> dict:
    """Compare HELIOS tau/P draws with the analytic uniform triangle law.

    The hidden uniforms both cover 10–100 days and the joint region is
    P <= tau. Within this region the generated log density keeps the product
    of the two uniform density constants.
    """
    declaration = options["joint_priors"]["tauP"]
    distribution = SupInfprior(declaration["params"], **declaration["args"])
    np.random.seed(SEED)
    tau, period = distribution.ravs(LAW_DRAWS)
    np.random.seed(SEED)
    assembled = engine.model.get_initial_values(["RV_P", "RV_tau"], LAW_DRAWS)
    np.testing.assert_array_equal(assembled, [period, tau])
    assert np.all((period >= 10) & (tau <= 100) & (tau >= period))
    joint = legacy_probes(engine)["joint_prior_term/tauP"]
    assert tuple(name for name, _ in joint.parameters) == ("RV_tau", "RV_P")
    scores = [float(joint.evaluate(np.array(values))) for values in ((70, 40), (40, 70), (10, 10), (110, 50))]
    np.testing.assert_allclose(scores, [-2*log(90), -np.inf, -2*log(90), -np.inf], atol=1e-10, rtol=1e-12)

    # The walker helper permits an override for one coordinate of the joint
    # pair. That proposal can fall outside the joint prior's support.
    np.random.seed(SEED)
    walkers = generate_random_init_pos(64, engine, {"RV_tau": {"mu": 40.0, "sigma": 1.0}})
    walker_tau, walker_period = (walkers[:, order.index(name)] for name in ("RV_tau", "RV_P"))
    invalid = int(np.count_nonzero(walker_tau < walker_period))
    assert invalid > 0
    return {"sample_count": LAW_DRAWS, "mean_tau_days": float(tau.mean()), "mean_period_days": float(period.mean()),
            "std_days_tau_period": [float(x.std()) for x in (tau, period)],
            "correlation": float(np.corrcoef(tau, period)[0, 1]),
            "outside_support": 0, "joint_logpdf_interior": scores[0],
            "joint_logpdf_swapped": "-inf", "override": {"walkers": 64, "tau_mu_days": 40, "tau_sigma_days": 1,
                                                        "violations": invalid}}


def configured_law(engine: ConfiguredPosterior, point: dict[str, float]) -> dict:
    """Probe registered marginal draws and the viability of an explicit ensemble.

    The draw matrix is test-local and uses canonical metadata, not legacy
    parameter objects. The explicit ensemble is a bounded proof input near
    a known finite physical point, not a prior-draw algorithm.
    """
    families = {"normal": NormalPrior, "uniform": UniformPrior}
    parameters = engine.free_parameters
    priors = [families[p.prior.category](**dict(p.prior.arguments)) for p in parameters]
    np.random.seed(SEED)
    draws = np.column_stack([prior.ravs(nb_values=LAW_DRAWS) for prior in priors])
    lower = np.array([prior.vmin for prior in priors])
    upper = np.array([prior.vmax for prior in priors])
    assert np.isfinite(draws).all() and np.all((draws >= lower) & (draws <= upper))
    finite_prior = sum(np.isfinite(engine.log_prior(row)) for row in draws[:POSTERIOR_DRAWS])
    finite_posterior = sum(np.isfinite(engine(row)) for row in draws[:POSTERIOR_DRAWS])
    assert finite_prior == POSTERIOR_DRAWS
    scales = [p.sigma if isinstance(p, NormalPrior) else p.vmax - p.vmin for p in priors]
    center = np.array([point[name] for name in engine.layout.names])
    rng = np.random.default_rng(ENSEMBLE_SEED)
    explicit = center + rng.normal(size=(2 * len(parameters), len(parameters))) * np.array(scales) * 0.001
    assert walkers_independent(explicit) and all(np.isfinite(engine(row)) for row in explicit)
    incl = draws[:, engine.layout.names.index("b_cosinc")]
    jitter_name = next(name for name in engine.layout.names if name.endswith("_jitter"))
    jitter = draws[:, engine.layout.names.index(jitter_name)]
    # At 0.1 the bounded inclination CDF is (Phi(1)-Phi(0))/(Phi(10)-Phi(0)).
    return {"parameters": [{"name": p.name, "meaning": p.meaning, "unit": p.unit, "prior": p.prior.category,
                            "arguments": dict(p.prior.arguments)} for p in parameters],
            "draw_matrix_shape": draws.shape, "support_violations": 0, "finite_prior_first_512": int(finite_prior),
            "finite_posterior_first_512": int(finite_posterior),
            "inclination_probability_le_0.1": float(np.mean(incl <= 0.1)),
            "inclination_probability_expected": float((ndtr(1) - ndtr(0)) / (ndtr(10) - ndtr(0))),
            "jitter_name": jitter_name, "jitter_sample_mean": float(jitter.mean()),
            "jitter_expected_mean": 0.025, "explicit_ensemble_shape": explicit.shape,
            "explicit_ensemble_finite": len(explicit), "emcee_independence_check": True}


def main() -> None:
    """Write deterministic shape, support, binding and initialization evidence."""
    logger.remove()
    source = json.loads((HERE / "reference_inputs.json").read_text())["cases"]["helios"]
    contexts = (("HELIOS", open_reference("helios", source)), ("A", open_euler_cam(1)),
                ("B", open_euler_cam(2)), ("C", open_euler_cam_independent()))
    try:
        analysis = importlib.import_module("lisa.explore_analyze.misc")
    except ImportError as exc:
        analysis_import = str(exc)
        if "cannot import name 'float_'" not in analysis_import:
            raise
        # Probe the caller behind the existing NumPy 2 import blocker.
        with patch.object(np, "float_", np.float64, create=True):
            analysis = importlib.import_module("lisa.explore_analyze.misc")
    else:
        analysis_import = "ok"
    report = {"seed": SEED, "ensemble_seed": ENSEMBLE_SEED, "environment": environment(),
              "analysis_unmodified_import": analysis_import, "cases": {}}
    for case, context in contexts:
        with context as (engine, options, _):
            names = list(engine.lnposteriors.dataset_db["all"].param_model_names_list)
            subsets = {"posterior": names, "reversed": names[::-1], "marginal_subset": [names[1], names[0]]}
            if case == "HELIOS":
                subsets.update(joint_pair=["RV_P", "RV_tau"], joint_subset=["RV_tau"], mixed_subset=["RV_tau", "RV_A"],
                               alias=["CaHK_tau"], fixed=["RV_HELIOS_inst_DeltaRV"])
            elif case == "B":
                subsets.update(alias=["LC_EulerCam_inst1_DeltaF"], fixed=["LC_EulerCam_inst0_contam"])
            result = legacy_shapes(engine, subsets)
            result["analysis_dataframe"] = outcome(analysis.generate_param_dataframe_from_priors, engine)
            result["walkers"] = {str(n): outcome(generate_random_init_pos, n, engine) for n in DRAW_COUNTS}
            fallback_order = list(set(names))
            for count in (2, 64):
                np.random.seed(SEED)
                walkers = generate_random_init_pos(count, engine)
                np.random.seed(SEED)
                draws = engine.model.get_initial_values(fallback_order, count, output_dico=True)
                np.testing.assert_array_equal(walkers, np.column_stack([draws[name] for name in names]))
            if case == "HELIOS":
                result["joint_law"] = helios_law(engine, options, names)
            else:
                point = (independent_points() if case == "C" else nominal_points())["eccentric"]
                result["configured_law"] = configured_law(
                    ConfiguredPosterior(resolve_run(engine.config_file.path)), point,
                )
            report["cases"][case] = result
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
