"""Expose R01 legacy diagnostics through backend-independent comparison probes.

Only this adapter knows about DocFunc databases and the legacy analysis API.
It translates output positions into dataset identities and retains the native
observation units. The configured posterior owns the evaluators and any state.
"""

from collections import defaultdict
from collections.abc import Callable, Mapping
from functools import partial

import numpy as np
from numpy.typing import NDArray

from lisa import Posterior
from lisa.posterior.core.model.datasim_docfunc import DatasimDocFunc
from lisa.posterior.core.prior.prior_docfunc import PriorDocFunc

from .comparison import Probe, Tolerance


def _marginal(theta: NDArray[np.float64], *, density: Callable[[float], float]) -> float:
    """Evaluate the natural-log prior density at the single native-unit slot."""
    return density(theta[0])


def documented_probe(
    entry: DatasimDocFunc | PriorDocFunc,
    units: Mapping[str, str | None],
    tolerance: Tolerance,
    *,
    evaluate: Callable[[NDArray[np.float64]], object] | None = None,
) -> Probe:
    """Bind the entry's own metadata to its function or an output adapter.

    Parameters
    ----------
    entry : DatasimDocFunc or PriorDocFunc
        Provides the exact order of the free input vector.
    units : mapping
        Legacy units by canonical parameter name.
    tolerance : Tolerance
        Comparison rule appropriate to the entry's outputs.
    evaluate : callable, optional
        A wrapper with the same local positional inputs as the entry.

    Returns
    -------
    Probe
        The callable, its ordered metadata and its comparison policy.

    Raises
    ------
    KeyError
        If the entry exposes a parameter absent from the model metadata.
    """
    parameters = tuple((name, units[name]) for name in entry.param_model_names_list)
    return Probe(parameters, entry.function if evaluate is None else evaluate, tolerance)


def legacy_probes(posterior: Posterior) -> dict[str, Probe]:
    """Collect predictions, residuals and densities from a configured reference.

    Parameters
    ----------
    posterior : Posterior
        Legacy posterior after create_allfunctions. Its datasets must remain
        accessible for analysis-grid component and GP predictions.

    Returns
    -------
    dict
        Probes keyed by diagnostic and dataset or likelihood group. Numeric
        outputs include native-unit means/residuals, seven-point component
        grids, GP means and standard deviations, and natural-log densities.
        Posterior output uses the configured scalar or blob convention.

    Notes
    -----
    Components use seven equally spaced times in each dataset's observed time
    range. A likelihood group follows the configured noise model and named GP
    or instrument grouping. Group probes rebuild the same legacy likelihood
    for the selected members and are appropriate for the R01 fixtures, where
    there is no shared residual fit across groups.

    Raises
    ------
    ValueError
        If a term has incomplete joint-prior metadata or a group rebuild
        requires fitted residual adjustments.
    """
    units = {
        parameter.full_name: parameter.unit
        for parameter in posterior.model.get_list_params(main=True, free=True, recursive=True)
    }
    whole = posterior.datasimulators.dataset_db["all"]
    datasets = {name: posterior.dataset_db[name] for name in whole.dataset_names_list}
    groups = defaultdict(list)
    noise_categories = {}
    for name in datasets:
        instrument = posterior.model.get_instmod(name)
        category = instrument.noise_model_category
        noise_categories[name] = category
        if category == "GP1D":
            noise = posterior.model.get_noise_model(category)
            _, identifier = noise.get_GP_model(instrument.full_name)
        else:
            identifier = instrument.full_name
        groups[f"{category}/{identifier}"].append(name)

    membership = {name: tuple(sorted(members)) for name, members in groups.items()}
    combined_tolerance = (
        Tolerance.GP_OR_SPLINE if "GP1D" in noise_categories.values() else Tolerance.PRIOR_OR_GAUSSIAN
    )

    def observed(theta: NDArray[np.float64]) -> dict[str, dict[str, NDArray[np.float64]]]:
        """Report means and data-minus-model residuals aligned by dataset name."""
        outputs = whole.function(theta)
        if not whole.multi_output:
            outputs = [outputs]
        return {
            name: {"mean": np.asarray(mean), "residual": data[name] - mean}
            for name, mean in zip(whole.dataset_names_list, outputs, strict=True)
        }

    data = {name: dataset.get_data() for name, dataset in datasets.items()}
    probes = {"observed": documented_probe(whole, units, Tolerance.MODEL, evaluate=observed)}

    def grouping(_: NDArray[np.float64]) -> dict[str, tuple[str, ...]]:
        """Report exact membership independent of prediction evaluation order."""
        return membership

    probes["likelihood_groups"] = Probe((), grouping, Tolerance.EXACT)
    individual_priors = posterior.lnpriors.individual
    active_names = posterior.lnpriors.dataset_db["all"].param_model_names_list
    for name in active_names:
        if name in individual_priors["marginal"]:
            evaluate = partial(_marginal, density=individual_priors["marginal"][name])
            probes[f"prior_term/{name}"] = Probe(((name, units[name]),), evaluate, Tolerance.PRIOR_OR_GAUSSIAN)
    joint = individual_priors["joint"]
    for label, term in joint["logpdf"].items():
        # The joint logpdf defines its own argument order, independent of any chain layout.
        ordered = sorted(
            (slot["idx"], name)
            for name, slot in joint["param_names"].items() if slot["ref"] == label
        )
        if [index for index, _ in ordered] != list(range(term["nb_param"])):
            raise ValueError(f"{label}: incomplete joint-prior parameter metadata")
        parameters = tuple((name, units[name]) for _, name in ordered)
        probes[f"joint_prior_term/{label}"] = Probe(parameters, term["function"], Tolerance.PRIOR_OR_GAUSSIAN)

    for name, dataset in datasets.items():
        instrument_name = posterior.model.get_instmod_fullname(dataset_name=name)
        times = dataset.get_time()
        grid = np.linspace(times.min(), times.max(), 7)
        for component, entry in posterior.datasimulators.instrument_db[instrument_name].items():
            evaluate = partial(
                posterior.compute_model, grid, name, key_obj=component,
                l_param_name=entry.param_model_names_list,
            )
            probes[f"prediction/{name}/{component}"] = documented_probe(
                entry, units, Tolerance.MODEL, evaluate=evaluate
            )
        if noise_categories[name] == "GP1D":
            entry = posterior.lnlikelihoods.dataset_db["all"]
            # The legacy analysis API treats None as one complete prediction batch.
            evaluate = partial(
                posterior.compute_model, grid, name, key_obj="GP",
                l_param_name=entry.param_model_names_list, split_GP_computation=None,
            )
            probes[f"prediction/{name}/GP"] = documented_probe(entry, units, Tolerance.MODEL, evaluate=evaluate)

    for label, database in (
        ("prior", posterior.lnpriors), ("likelihood", posterior.lnlikelihoods),
        ("posterior", posterior.lnposteriors),
    ):
        for name, entry in database.dataset_db.items():
            if entry is None:
                continue  # An incomplete joint prior cannot supply a subset density.
            tolerance = Tolerance.PRIOR_OR_GAUSSIAN
            if label != "prior" and (name == "all" or noise_categories.get(name) == "GP1D"):
                tolerance = combined_tolerance
            probes[f"{label}/{name}"] = documented_probe(entry, units, tolerance)

    for group, members in membership.items():
        dataset_objects = [datasets[name] for name in members]
        simulator = posterior.model.create_datasimulator_4_ldataset(
            l_dataset_obj=dataset_objects, dataset_db=posterior.dataset_db,
        )[posterior.model.key_whole]
        entry, adjustments = posterior.model._create_lnlikelihood(simulator, posterior.dataset_db)
        if adjustments:
            raise ValueError(f"{group}: group probes require fixtures without fitted residual adjustments")
        tolerance = Tolerance.GP_OR_SPLINE if group.startswith("GP1D/") else Tolerance.PRIOR_OR_GAUSSIAN
        probes[f"group/{group}"] = documented_probe(entry, units, tolerance)
    return probes
