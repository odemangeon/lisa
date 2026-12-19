"""Open configured exploration metadata and committed samples independently of science."""

from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass, replace
from functools import cached_property
import json
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from .predictions import (
    DEFAULT_MEMORY_BYTES, ComponentSelection, ObservedPrediction, ObservedVisit, PredictionBatch, PredictionKey,
    _components, collect_predictions, grid_components, observed_components,
)
from .samples import ESTIMATORS, JointSamples, PosteriorSelection, SampleParameter, Selection, _normalize_walkers
from ..sampling.run_directory import read_chain, read_run_records
from ..sampling.snapshot import read_snapshot

if TYPE_CHECKING:
    from ..posterior.core.configured_posterior import ConfiguredPosterior
    from ..posterior.core.run_spec import RunSpec
    from ..posterior.core.photometric_grid import AstrophysicalPrediction


@dataclass(frozen=True)
class EstimatorComparison:
    """Named estimates, re-evaluated scores and pairwise parameter differences.

    Differences have shape (method, method, parameter) and are left minus
    right in the original physical units or in units of posterior scale.
    """

    estimates: object
    scores: object
    differences: object
    scaled_differences: object
    settings: dict


class ExplorationRun:
    """Read-only handle with pinned metadata and lazily reconstructed science.

    A read grabs a brief cooperative lock for HDF5 access. Other processes
    can extend the chain between reads. Replacement of the run directory is
    detected by the immutable HDF metadata binding.
    """

    def __init__(self, path: Path) -> None:
        """Pin the run identity and immutable metadata without reading HDF5."""
        self.path = path
        self._manifest, self._record, self._environment = read_run_records(path)
        self.parameters = tuple(SampleParameter(**p) for p in self._manifest["science"]["parameters"])

    @property
    def scientific_identity(self) -> str:
        """Return the SHA-256 identity of the resolved scientific snapshot."""
        return self._manifest["scientific_identity"]

    @property
    def run_id(self) -> str:
        """Return the identity of this independent sampling trajectory."""
        return self._record["run_id"]

    @property
    def parameter_names(self) -> tuple[str, ...]:
        """Return canonical names in the stored sample column order."""
        return tuple(p.name for p in self.parameters)

    @property
    def metadata(self) -> dict:
        """Return independent copies of the manifest, sampler and environment metadata."""
        from copy import deepcopy

        return deepcopy({"manifest": self._manifest, "exploration": self._record,
                         "environment": self._environment})

    @cached_property
    def spec(self) -> "RunSpec":
        """Return the verified immutable resolved science, including observations."""
        return read_snapshot(self.path, manifest=self._manifest)

    @property
    def observations(self) -> dict:
        """Return scored and auxiliary records in native observation order.

        Returns
        -------
        dict
            Records keyed by dataset identity. For a spline match, look up
            each name in `match.indicators` and select the column whose name
            equals the record's `value_column`. Its values align row by row
            with the light curve named by `match.dataset`.
        """
        return {dataset.name: dataset for dataset in (*self.spec.datasets, *self.spec.auxiliary)}

    @cached_property
    def posterior_model(self) -> "ConfiguredPosterior":
        """Build the science lazily for sequential predictions and score evaluation."""
        from ..posterior.core.configured_posterior import ConfiguredPosterior

        return ConfiguredPosterior(self.spec)

    @property
    def execution_history(self) -> tuple[dict, ...]:
        """Return the recorded start/end execution events of the pinned run."""
        from ..sampling.run_directory import run_lock

        with run_lock(self.path, purpose="read execution history"):
            _, current, _ = read_run_records(self.path)
            if current["run_id"] != self.run_id:
                raise ValueError("The exploration directory has been replaced.")
            path = self.path / "history.jsonl"
            if not path.exists():
                return ()
            return tuple(json.loads(line) for line in path.read_text(encoding="utf-8").splitlines())

    @property
    def shape(self) -> tuple[int, int, int]:
        """Return current committed (step, walker, parameter) dimensions."""
        with read_chain(self.path, self._record) as (_, committed):
            return committed, self._record["n_walkers"], self._record["n_dim"]

    @property
    def acceptance_fraction(self) -> np.ndarray:
        """Return per-walker accepted-step fractions for the entire chain."""
        with read_chain(self.path, self._record) as (group, committed):
            if not committed:
                raise ValueError("Acceptance fraction requires committed samples.")
            return group["accepted"][:] / committed

    def get_posterior(
        self, *, discard: int = 0, thin: int = 1, stop: int | None = None,
        walkers: Sequence[int] | np.ndarray | None = None, walker_rationale: str | None = None,
    ) -> PosteriorSelection:
        """Read a nonempty half-open selection from the committed ensemble.

        Parameters
        ----------
        discard, thin, stop : int, int, int or None, optional
            Skip discard initial steps. Retain discard, discard+thin, ...
            before exclusive stop. None uses the current committed length.
        walkers : sequence of int, ndarray or None, optional
            Nonempty ordered sequence of unique original zero-based walker
            IDs. None reads all walkers in stored order.
        walker_rationale : str or None, optional
            User explanation of the walker selection, retained as provenance.

        Returns
        -------
        PosteriorSelection
            Aligned sample arrays, scores and metadata owned by this selection.

        Raises
        ------
        ValueError
            For an empty or out-of-range selection, invalid or duplicate
            walker IDs, unsupported inputs or incompatible chain.
        """
        if type(discard) is not int or discard < 0 or type(thin) is not int or thin < 1:
            raise ValueError("Selection requires nonnegative integer discard and positive integer thin.")
        ids = _normalize_walkers(walkers)
        if ids is not None and max(ids) >= self._record["n_walkers"]:
            raise ValueError(f"Walker IDs must be in [0, {self._record['n_walkers']}).")
        with read_chain(self.path, self._record) as (group, committed):
            end = committed if stop is None else stop
            if type(end) is not int or not discard < end <= committed:
                raise ValueError("Selection must be nonempty and within committed chain bounds.")
            selection = Selection(self.run_id, self.scientific_identity, committed, discard, end, thin,
                                  ids, walker_rationale)
            iterations = slice(discard, end, thin)
            if ids is None:
                chain, posterior = group["chain"][iterations], group["log_prob"][iterations]
                blobs = group["blobs"][iterations] if "blobs" in group else None
            else:
                # HDF5 fancy indexing requires increasing indices. Read only
                # the selected columns and restore their requested order.
                positions = np.argsort(ids)
                ordered_ids = np.asarray(ids)[positions]
                restore = np.argsort(positions)
                already_ordered = np.array_equal(restore, np.arange(len(ids)))

                def read(name: str) -> np.ndarray:
                    """Gather one aligned HDF dataset in requested walker order."""
                    values = group[name][iterations, ordered_ids, ...]
                    return values if already_ordered else np.take(values, restore, axis=1)

                chain, posterior = read("chain"), read("log_prob")
                blobs = read("blobs") if "blobs" in group else None
        likelihood, prior = (None, None) if blobs is None else (blobs["log_likelihood"], blobs["log_prior"])
        for array in (chain, posterior, likelihood, prior):
            if array is not None:
                array.setflags(write=False)
        return PosteriorSelection(chain, posterior, likelihood, prior, self.parameters, selection)

    def replay_selection(self, selection: Selection | Mapping) -> PosteriorSelection:
        """Reopen a saved selection with its original metadata and sample order.

        Parameters
        ----------
        selection : Selection or mapping
            Selection or the selection record from a named analysis manifest.
            Older all-walker records omit the optional walker fields.

        Returns
        -------
        PosteriorSelection
            The identical pinned step/walker grid, including the original
            committed length, walker order and rationale after extension.

        Raises
        ------
        ValueError
            If the selection is invalid, belongs to another run or science,
            or the run no longer contains its recorded committed length.
        """
        saved = selection if isinstance(selection, Selection) else Selection.from_record(selection)
        if saved.run_id != self.run_id or saved.scientific_identity != self.scientific_identity:
            raise ValueError("The saved selection belongs to a different exploration or science identity.")
        if (type(saved.committed_steps) is not int or type(saved.stop) is not int
                or not 0 < saved.stop <= saved.committed_steps):
            raise ValueError("The saved selection has invalid committed bounds.")
        current = self.get_posterior(discard=saved.start, thin=saved.thin, stop=saved.stop,
                                     walkers=saved.walkers, walker_rationale=saved.walker_rationale)
        if current.selection.committed_steps < saved.committed_steps:
            raise ValueError("The exploration has fewer committed steps than the saved selection.")
        return replace(current, selection=saved)

    def _require_selection(self, samples: PosteriorSelection | JointSamples) -> None:
        """Check that the scientific and parameter identities match this chain."""
        if (samples.selection.run_id != self.run_id or samples.selection.scientific_identity != self.scientific_identity
                or samples.parameters != self.parameters):
            raise ValueError("The sample selection belongs to a different exploration or parameter layout.")
        if (isinstance(samples, JointSamples) and samples.selection.walkers is not None
                and not np.isin(samples.walker, samples.selection.walkers).all()):
            raise ValueError("Joint sample walker IDs fall outside the selected ensemble.")

    def _observed(self, theta: np.ndarray, datasets: tuple[str, ...], *, include_splines: bool) -> ObservedPrediction:
        """Combine scientific diagnostics with native observations on identical rows."""
        engine = self.posterior_model
        if include_splines:
            models, stages = engine.predict_with_splines(theta, datasets=datasets)
        else:
            models, stages = engine.predict(theta, datasets=datasets), ()
        inputs = {record.name: record for record in self.spec.datasets}
        visits = []
        for model in models:
            record = inputs[model.dataset]
            columns = {column.name: column.values for column in record.columns}
            if not np.isfinite(model.mean).all():
                raise ValueError(f"{model.dataset}: nonfinite configured observed-frame model.")
            visits.append(ObservedVisit(columns[record.time_column], columns[record.flux_column],
                                        columns[record.uncertainty_column], model))
        return ObservedPrediction(tuple(visits), stages)

    def predict(
        self, theta: np.ndarray | JointSamples, *, datasets: tuple[str, ...] | list[str] | None = None,
        components: ComponentSelection | None = None, include_splines: bool = False,
        max_bytes: int = DEFAULT_MEMORY_BYTES,
    ) -> ObservedPrediction | PredictionBatch:
        """Evaluate the complete observed-frame model with its joint spline fits.

        Parameters
        ----------
        theta : ndarray, shape (n_free,), or JointSamples
            Canonical physical coordinates or an identified set of samples.
        datasets : sequence of str or None, optional
            Light curves to return. All shared fit members still participate.
        components : sequence or None, optional
            For batch evaluation, retain these component names or identity
            tuples such as ('spline', operation_name). Default is 'mean'.
        include_splines : bool, optional
            For a single vector, retain fitted stages, training inputs and
            corrections in declared order from the same evaluation.
        max_bytes : int, optional
            Limit on retained batch arrays, excluding model workspace.

        Returns
        -------
        ObservedPrediction or PredictionBatch
            Aligned diagnostics for one vector or selected arrays per sample.

        Raises
        ------
        ValueError
            For invalid dataset selection, components with a single vector
            or fitted traces with a batch.

        Notes
        -----
        With `include_splines=True`, inspect `result.splines` in operation
        order. Match `stage.corrections[j]` to the native indicator columns
        in `run.observations` named by `stage.definition.matches[j]`.
        Pair `stage.fitted.coordinates` with `stage.centered_residuals` in
        fit order. Shared stages retain all members even for one returned
        visit. See docs/architecture_refactoring/B3A_SPLINES.md for plots.
        """
        records = {record.name: record for record in self.spec.datasets}
        names = tuple(records) if datasets is None else tuple(datasets)
        if not names or len(set(names)) != len(names) or set(names) - records.keys():
            raise ValueError("Select distinct scored datasets for predictions.")
        if not isinstance(theta, JointSamples):
            if components is not None:
                raise ValueError(
                    "predict: for one parameter vector, omit components and inspect "
                    "result.visit(dataset).model.mean. For multiple samples, pass JointSamples as theta "
                    "from run.get_posterior().draw_samples(n_samples, seed=42) with components."
                )
            return self._observed(np.asarray(theta, dtype=np.float64), names, include_splines=include_splines)
        if include_splines:
            raise ValueError("Fitted spline traces are available for one vector at a time.")
        self._require_selection(theta)
        request = _components(("mean",) if components is None else components)
        times = {name: next(column.values for column in records[name].columns
                            if column.name == records[name].time_column) for name in names}
        engine = self.posterior_model
        indices = {name: list(records).index(name) for name in names}

        def evaluate(vector: np.ndarray) -> dict:
            if request == (("mean",),):
                means = engine.mean(vector)
                return {PredictionKey(name, ("mean",)): means[index] for name, index in indices.items()}
            return observed_components(self._observed(vector, names, include_splines=False), request)

        return collect_predictions(theta, request, evaluate, times, max_bytes)

    def predict_astrophysical(
        self, theta: np.ndarray | JointSamples, *, time: np.ndarray, dataset: str,
        components: ComponentSelection | None = None, max_bytes: int = DEFAULT_MEMORY_BYTES,
    ) -> "AstrophysicalPrediction | PredictionBatch":
        """Evaluate configured astrophysical flux on explicit exposure midpoints.

        Parameters
        ----------
        theta : ndarray, shape (n_free,), or JointSamples
            Physical coordinates in canonical order, or identified joint rows.
        time : ndarray, shape (n_time,)
            Times in days on the selected dataset's time system.
        dataset : str
            Scored dataset identifying the bandpass and exposure conventions.
        components : sequence or None, optional
            Batch array selection. The default retains the total astrophysical
            flux. Requesting intrinsic phase components only skips transit,
            visibility and instrumental work.
        max_bytes : int, optional
            Limit on retained batch arrays, excluding model workspace.

        Returns
        -------
        AstrophysicalPrediction or PredictionBatch
            Zero-centered normalized astrophysical flux. No indicator or
            observation arrays are needed for arbitrary-time prediction.

        Raises
        ------
        ValueError
            If components are requested for a single vector. Omit them to
            inspect the structured grid or supply JointSamples for a batch.
        """
        from ..posterior.core.photometric_grid import AstrophysicalGrid

        if not isinstance(theta, JointSamples):
            if components is not None:
                raise ValueError(
                    "predict_astrophysical: for one parameter vector, omit components and inspect "
                    "grid.total. For multiple samples, pass JointSamples as theta "
                    "from run.get_posterior().draw_samples(n_samples, seed=42) with components."
                )
            return AstrophysicalGrid(self.spec, dataset, time).predict(np.asarray(theta, dtype=np.float64))
        self._require_selection(theta)
        request = _components(("astrophysical",) if components is None else components)
        intrinsic_only = all(key[0] in {"phase_intrinsic", "intrinsic_planet_flux"} for key in request)
        phase_models = ({key[1:] for key in request} if intrinsic_only
                        and all(key[0] == "phase_intrinsic" for key in request) else None)
        grid = AstrophysicalGrid(self.spec, dataset, time, intrinsic_only=intrinsic_only, phase_models=phase_models)

        def evaluate(vector: np.ndarray) -> dict:
            return grid_components(grid.predict(vector), request)

        return collect_predictions(theta, request, evaluate, {dataset: grid.time}, max_bytes)

    def save_analysis(self, name: str, posterior: PosteriorSelection, **outputs) -> Path:
        """Save an explicit posterior selection and named products under this run."""
        from .export import save_analysis

        return save_analysis(self, name, posterior, **outputs)

    def derive_orbit(self, samples: JointSamples, *, dataset: str, planet: str | None = None,
                     star: str | None = None, external=None, functions=None):
        """Return sample-aligned orbital quantities and user-defined physical outputs.

        The orbit follows the specified configured dataset and planet. External
        inputs explicitly carry units, provenance and any joint draw alignment.
        """
        from .derived import derive_orbit

        self._require_selection(samples)
        return derive_orbit(self.spec, samples, dataset=dataset, planet=planet, star=star,
                            external=external, functions=functions)

    def evaluate_samples(self, samples: JointSamples):
        """Scientifically re-evaluate complete draws, including runs without blobs.

        Returns a DataFrame of natural-log scores indexed by (step, walker).
        Invalid prior or recognized scientific domain failures remain explicit.
        """
        import pandas as pd

        self._require_selection(samples)
        scores = [self.posterior_model.with_blobs(theta, strict_native_errors=True) for theta in samples.values]
        return pd.DataFrame(scores, columns=["log_posterior", "log_likelihood", "log_prior"],
                            index=pd.MultiIndex.from_arrays([samples.step, samples.walker], names=["step", "walker"]))

    def compare_estimators(self, posterior: PosteriorSelection, *, methods=None, hdi_mass: float = .03,
                           circular=None) -> EstimatorComparison:
        """Compare marginal and joint constructions in the fitted scientific model.

        Methods absent from the default list when blobs are unavailable may
        be calculated separately from explicitly re-evaluated joint samples.
        Empirical percentile uses the fraction of tied-or-lower stored log
        posteriors. Pairwise circular differences follow the supplied domains.
        Low density does not invalidate a marginal summary or test convergence.
        """
        import pandas as pd
        import xarray as xr

        self._require_selection(posterior)
        if methods is None:
            methods = ESTIMATORS if posterior.log_likelihood is not None else ESTIMATORS[:-1]
        methods = tuple(methods)
        if not methods or len(methods) != len(set(methods)):
            raise ValueError("Select distinct estimator methods.")
        engine = self.posterior_model
        maximum = float(np.max(posterior.log_posterior))
        anchor = posterior.get_estimate("max_posterior")
        anchor_scores = engine.with_blobs(anchor, strict_native_errors=True)
        index = int(np.argmax(posterior.log_posterior))
        if (anchor_scores[0] != maximum or
                (posterior.log_likelihood is not None
                 and anchor_scores[1:] != (posterior.log_likelihood.ravel()[index], posterior.log_prior.ravel()[index]))):
            raise ValueError("Scientific reconstruction disagrees with stored maximum sample scores.")
        domains = posterior._circular(circular)
        vectors = np.array([posterior.get_estimate(method, hdi_mass=hdi_mass, circular=domains)
                            for method in methods])
        reports = []
        for method, vector in zip(methods, vectors, strict=True):
            log_post, like, prior = (engine.with_blobs(vector, strict_native_errors=True)
                                     if np.isfinite(vector).all() else (-np.inf, None, None))
            reports.append({"method": method, "log_posterior": log_post, "log_likelihood": like, "log_prior": prior,
                            "delta_from_sample_max": log_post - maximum, "valid": bool(np.isfinite(log_post)),
                            "empirical_fraction_at_or_below": float(np.mean(posterior.log_posterior <= log_post))})
        differences = vectors[:, None, :] - vectors[None, :, :]
        for name, domain in domains.items():
            slot = self.parameter_names.index(name)
            differences[..., slot] = domain.difference(vectors[:, None, slot], vectors[None, :, slot])
        scales = posterior.summary(credible_levels=(), circular=domains)["std"].to_numpy()
        scaled = np.full_like(differences, np.nan)
        np.divide(differences, scales, out=scaled, where=scales > 0)
        dims = ("method", "reference", "parameter")
        coords = dict(method=list(methods), reference=list(methods), parameter=list(self.parameter_names))
        return EstimatorComparison(pd.DataFrame(vectors, index=methods, columns=self.parameter_names),
                                   pd.DataFrame(reports).set_index("method"),
                                   xr.DataArray(differences, coords=coords, dims=dims),
                                   xr.DataArray(scaled, coords=coords, dims=dims),
                                   {"methods": list(methods), "hdi_mass": hdi_mass,
                                    "parent_selection": posterior.selection.to_record(),
                                    "circular": {name: asdict(domain) for name, domain in domains.items()}})


def open_run(path: str | Path) -> ExplorationRun:
    """Open an existing self-contained run without importing native scientific models."""
    run = Path(path).expanduser().absolute()
    if run.is_symlink() or not run.is_dir():
        raise ValueError(f"Expected a self-contained exploration directory at {run}.")
    return ExplorationRun(run)
