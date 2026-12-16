"""Open configured exploration metadata and committed samples independently of science."""

from dataclasses import dataclass
from functools import cached_property
import json
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from .samples import ESTIMATORS, JointSamples, PosteriorSelection, SampleParameter, Selection
from ..sampling.run_directory import read_chain, read_run_records
from ..sampling.snapshot import read_snapshot

if TYPE_CHECKING:
    from ..posterior.core.configured_posterior import ConfiguredPosterior
    from ..posterior.core.run_spec import RunSpec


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
        """Return scored and auxiliary observation records keyed by dataset identity."""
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

    def get_posterior(self, *, discard: int = 0, thin: int = 1, stop: int | None = None) -> PosteriorSelection:
        """Read a nonempty half-open selection from the committed ensemble.

        Parameters
        ----------
        discard, thin, stop : int, int, int or None, optional
            Skip discard initial steps. Retain discard, discard+thin, ...
            before exclusive stop. None uses the current committed length.

        Returns
        -------
        PosteriorSelection
            Aligned sample arrays, scores and metadata owned by this selection.

        Raises
        ------
        ValueError
            For an empty or out-of-range selection, or incompatible chain.
        """
        if type(discard) is not int or discard < 0 or type(thin) is not int or thin < 1:
            raise ValueError("Selection requires nonnegative integer discard and positive integer thin.")
        with read_chain(self.path, self._record) as (group, committed):
            end = committed if stop is None else stop
            if type(end) is not int or not discard < end <= committed:
                raise ValueError("Selection must be nonempty and within committed chain bounds.")
            selection = Selection(self.run_id, self.scientific_identity, committed, discard, end, thin)
            iterations = slice(discard, end, thin)
            chain, posterior = group["chain"][iterations], group["log_prob"][iterations]
            blobs = group["blobs"][iterations] if "blobs" in group else None
        likelihood, prior = (None, None) if blobs is None else (blobs["log_likelihood"], blobs["log_prior"])
        for array in (chain, posterior, likelihood, prior):
            if array is not None:
                array.setflags(write=False)
        return PosteriorSelection(chain, posterior, likelihood, prior, self.parameters, selection)

    def _require_selection(self, samples: PosteriorSelection | JointSamples) -> None:
        """Check that the scientific and parameter identities match this chain."""
        if (samples.selection.run_id != self.run_id or samples.selection.scientific_identity != self.scientific_identity
                or samples.parameters != self.parameters):
            raise ValueError("The sample selection belongs to a different exploration or parameter layout.")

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
                                   xr.DataArray(scaled, coords=coords, dims=dims))


def open_run(path: str | Path) -> ExplorationRun:
    """Open an existing self-contained run without importing native scientific models."""
    run = Path(path).expanduser().absolute()
    if run.is_symlink() or not run.is_dir():
        raise ValueError(f"Expected a self-contained exploration directory at {run}.")
    return ExplorationRun(run)
