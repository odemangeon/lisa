"""Named statistical selections and complete joint draws, independent of science engines."""

from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass
from numbers import Integral
from typing import Literal

import numpy as np

from .statistics import Circular, interval as credible_interval, marginal, probability
from .convergence import ConvergenceHistory, ConvergenceReport, parameter_report, prefix_history
from ..sampling.convergence import Autocorrelation, autocorrelation


ESTIMATORS = ("marginal_mean", "marginal_median", "marginal_hdi_mean", "joint_hdr_mean",
              "max_posterior", "max_likelihood")


def _normalize_walkers(walkers: Sequence[int] | np.ndarray | None) -> tuple[int, ...] | None:
    """Validate an explicit ordered sequence of unique nonnegative original IDs.

    None preserves the all-walker convention. The run reader checks the upper
    bound against the stored ensemble size.
    """
    if walkers is None:
        return None
    if isinstance(walkers, np.ndarray):
        if walkers.ndim != 1:
            raise ValueError("walkers must be a one-dimensional sequence of original walker IDs.")
    elif not isinstance(walkers, Sequence) or isinstance(walkers, (str, bytes, bytearray, memoryview)):
        raise ValueError("walkers must be an ordered sequence of original walker IDs or None.")
    if any(isinstance(walker, bool) or not isinstance(walker, Integral) or walker < 0 for walker in walkers):
        raise ValueError("Walker IDs must be nonnegative integers.")
    ids = tuple(int(walker) for walker in walkers)
    if not ids:
        raise ValueError("Walker selection must be nonempty.")
    if len(set(ids)) != len(ids):
        raise ValueError("Walker selection requires unique original IDs.")
    return ids


@dataclass(frozen=True)
class SampleParameter:
    """Canonical sample coordinate with scientific meaning and physical unit."""

    name: str
    meaning: str
    unit: str


@dataclass(frozen=True)
class Selection:
    """Pinned run identity, half-open committed range and optional walker order.

    Attributes
    ----------
    run_id, scientific_identity : str
        Stored trajectory and resolved scientific identities.
    committed_steps, start, stop, thin : int
        Original committed length at selection, zero-based inclusive start,
        exclusive stop and retained step spacing.
    walkers : tuple of int or None, optional
        Ordered original zero-based walker IDs. None includes all walkers in
        stored order, preserving the original all-walker metadata convention.
    walker_rationale : str or None, optional
        User-supplied rationale for the walker selection.
    """

    run_id: str
    scientific_identity: str
    committed_steps: int
    start: int
    stop: int
    thin: int
    walkers: tuple[int, ...] | None = None
    walker_rationale: str | None = None

    def __post_init__(self) -> None:
        """Own an immutable ordered ID tuple, including when loaded from JSON."""
        object.__setattr__(self, "walkers", _normalize_walkers(self.walkers))
        if self.walker_rationale is not None and not isinstance(self.walker_rationale, str):
            raise ValueError("walker_rationale must be a string or None.")

    def to_record(self) -> dict:
        """Return JSON-compatible metadata, omitting unused walker fields."""
        record = asdict(self)
        if self.walkers is None:
            del record["walkers"]
        else:
            record["walkers"] = list(self.walkers)
        if self.walker_rationale is None:
            del record["walker_rationale"]
        return record

    @classmethod
    def from_record(cls, record: Mapping) -> "Selection":
        """Restore selection metadata from a current or earlier all-walker export."""
        if not isinstance(record, Mapping):
            raise ValueError("Expected a selection metadata mapping.")
        try:
            return cls(**dict(record))
        except TypeError as exc:
            raise ValueError("Invalid selection metadata.") from exc


@dataclass(frozen=True)
class JointSamples:
    """Sample-major parameter vectors aligned with original step and walker IDs.

    Values have shape (n_samples, n_parameters) in layout order. Step and
    walker are zero-based integer arrays with shape (n_samples,). Log
    likelihood and log prior are None when no blobs were stored.
    """

    values: np.ndarray
    step: np.ndarray
    walker: np.ndarray
    log_posterior: np.ndarray
    log_likelihood: np.ndarray | None
    log_prior: np.ndarray | None
    parameters: tuple[SampleParameter, ...]
    selection: Selection
    seed: int | None = None

    def named(self) -> dict[str, np.ndarray]:
        """Return sample-aligned column views keyed by canonical name."""
        return {p.name: self.values[:, slot] for slot, p in enumerate(self.parameters)}

    def subset(self, indices: np.ndarray) -> "JointSamples":
        """Select complete rows and retain their original identities and scores."""
        return JointSamples(self.values[indices], self.step[indices], self.walker[indices],
                            self.log_posterior[indices],
                            None if self.log_likelihood is None else self.log_likelihood[indices],
                            None if self.log_prior is None else self.log_prior[indices],
                            self.parameters, self.selection, self.seed)

    def to_dataframe(self):
        """Return a pandas frame indexed by original (step, walker)."""
        import pandas as pd

        columns = self.named()
        stats = {"log_posterior": self.log_posterior}
        if self.log_likelihood is not None:
            stats.update(log_likelihood=self.log_likelihood, log_prior=self.log_prior)
        if columns.keys() & stats.keys():
            raise ValueError("A parameter name conflicts with a statistic column.")
        index = pd.MultiIndex.from_arrays([self.step, self.walker], names=["step", "walker"])
        frame = pd.DataFrame(columns | stats, index=index)
        frame.attrs["units"] = {p.name: p.unit for p in self.parameters}
        return frame


@dataclass(frozen=True)
class PosteriorSelection:
    """Named view of a stored emcee ensemble at explicitly selected iterations.

    Chain coordinates have shape (step, selected walker, parameter) in
    requested walker order, canonical parameter order and physical units.
    Scores and optional blobs share the first two dimensions. Draws are
    flattened in step-major order, then by requested walker order.
    """

    chain: np.ndarray
    log_posterior: np.ndarray
    log_likelihood: np.ndarray | None
    log_prior: np.ndarray | None
    parameters: tuple[SampleParameter, ...]
    selection: Selection

    @property
    def steps(self) -> np.ndarray:
        """Return original zero-based committed step coordinates."""
        return np.arange(self.selection.start, self.selection.stop, self.selection.thin)

    @property
    def walkers(self) -> np.ndarray:
        """Return original zero-based walker IDs in the selected column order."""
        if self.selection.walkers is None:
            return np.arange(self.chain.shape[1])
        ids = np.asarray(self.selection.walkers, dtype=np.intp)
        if len(ids) != self.chain.shape[1]:
            raise ValueError("Walker metadata does not match the selected chain columns.")
        return ids

    def get_chain(self, *, flat: bool = False) -> np.ndarray:
        """Return (step, walker, parameter) samples or a step-major 2D view."""
        return self.chain.reshape(-1, self.chain.shape[-1]) if flat else self.chain

    def named(self) -> dict[str, np.ndarray]:
        """Return (step, walker) arrays keyed by canonical parameter name."""
        return {p.name: self.chain[..., slot] for slot, p in enumerate(self.parameters)}

    def _joint(self, indices: np.ndarray, seed: int | None = None) -> JointSamples:
        """Gather flat indices without materializing unused coordinates."""
        step, position = np.divmod(indices, self.chain.shape[1])
        selection = (step, position)
        return JointSamples(self.chain[selection], self.steps[step], self.walkers[position],
                            self.log_posterior[selection],
                            None if self.log_likelihood is None else self.log_likelihood[selection],
                            None if self.log_prior is None else self.log_prior[selection],
                            self.parameters, self.selection, seed)

    def draw_samples(self, n_samples: int, *, seed: int | None = None, replace: bool = False) -> JointSamples:
        """Randomly select complete joint draws with NumPy's seedable generator.

        The sample population is the selected step/walker grid. By default
        each source identity is returned at most once.
        """
        if type(n_samples) is not int or n_samples < 1:
            raise ValueError("n_samples must be a positive integer.")
        if seed is not None and (type(seed) is not int or seed < 0):
            raise ValueError("seed must be a nonnegative integer.")
        if type(replace) is not bool:
            raise ValueError("replace must be Boolean.")
        rng_seed = np.random.SeedSequence(seed)
        rng = np.random.default_rng(rng_seed)
        return self._joint(rng.choice(self.log_posterior.size, n_samples, replace=replace), int(rng_seed.entropy))

    def to_dataframe(self):
        """Return all selected draws indexed by original (step, walker) IDs."""
        return self._joint(np.arange(self.log_posterior.size)).to_dataframe()

    def to_xarray(self):
        """Return an xarray Dataset with step, walker and named parameter axes."""
        import xarray as xr

        dims = ("step", "walker")
        data = {"value": (dims + ("parameter",), self.chain),
                "log_posterior": (dims, self.log_posterior)}
        if self.log_likelihood is not None:
            data.update(log_likelihood=(dims, self.log_likelihood), log_prior=(dims, self.log_prior))
        return xr.Dataset(data, coords={"step": self.steps, "walker": self.walkers,
                                       "parameter": [p.name for p in self.parameters],
                                       "unit": ("parameter", [p.unit for p in self.parameters]),
                                       "meaning": ("parameter", [p.meaning for p in self.parameters])})

    def to_arviz(self):
        """Return InferenceData for interoperability and visualization.

        ArviZ's chain axis encodes interacting ensemble walkers. Diagnostics
        requiring independently initialized chains cannot be inferred from it.
        """
        import arviz as az
        import xarray as xr

        axes = ("chain", "draw")
        coords = {"chain": self.walkers, "draw": self.steps}
        attributes = {"sampling": "emcee ensemble; chain coordinate denotes an interacting walker"}
        parameters = {p.name: (axes, self.chain[..., slot].T, {"unit": p.unit, "meaning": p.meaning})
                      for slot, p in enumerate(self.parameters)}
        stats = {"lp": (axes, self.log_posterior.T)}
        if self.log_likelihood is not None:
            stats.update(log_likelihood=(axes, self.log_likelihood.T), log_prior=(axes, self.log_prior.T))
        return az.InferenceData(posterior=xr.Dataset(parameters, coords=coords, attrs=attributes),
                                sample_stats=xr.Dataset(stats, coords=coords, attrs=attributes))

    def diagnostics(self, *, tol: float = 50.) -> Autocorrelation:
        """Return integrated autocorrelation time and approximate ESS when reliable."""
        return autocorrelation(self.chain, thin=self.selection.thin, tol=tol)

    def parameter_diagnostics(self, *, tol: float = 50.) -> ConvergenceReport:
        """Report qualified, provisional and unavailable autocorrelation estimates.

        Parameters
        ----------
        tol : float, optional
            Positive finite minimum retained length/tau ratio. Uses the same
            criterion as diagnostics and the emcee walker-averaged estimator.

        Returns
        -------
        ConvergenceReport
            One row per canonical free parameter, with tau in retained and
            original steps, approximate ESS, projected extra original steps,
            qualification status and affected original walker IDs.

        Notes
        -----
        This explicit analysis operation uses every walker in the selection. Provisional
        estimates are excluded from automatic stopping. ESS is approximate
        for interacting ensemble walkers. The projection assumes a stable
        estimate and the same retained spacing. A length-qualified estimate
        alone cannot establish convergence or stationarity.
        """
        return parameter_report(self, tol=tol)

    def diagnostic_history(
        self, *, stops: Sequence[int] | None = None, every: int | None = None, tol: float = 50.,
        credible_levels: Sequence[float] = (.68, .997),
        interval: Literal["hdi", "eti", "multimodal"] = "hdi",
        circular: Mapping[str, Circular] | None = None, bins: int = 64,
    ) -> ConvergenceHistory:
        """Calculate cumulative prefix diagnostics and empirical marginal summaries.

        Parameters
        ----------
        stops : sequence of int or None, optional
            Increasing exclusive original committed step endpoints, within
            this selection. Each endpoint must add at least one retained row.
        every : int or None, optional
            Evaluate every this many retained steps per walker, including the
            full selection at the end. Specify exactly one of stops or every.
        tol : float, optional
            Minimum retained length/tau ratio for the per-parameter report.
        credible_levels : sequence of float, optional
            Requested probability masses in (0, 1].
        interval : {'hdi', 'eti', 'multimodal'}, optional
            Existing empirical credible interval convention.
        circular : mapping of str to Circular or None, optional
            Explicit periodic domains for marginal medians and intervals.
            Autocorrelation uses the stored sampled coordinates.
        bins : int, optional
            Histogram bin count for multimodal credible intervals.

        Returns
        -------
        ConvergenceHistory
            Parent selection, summary settings and numerical prefix records
            in order. All retain the same discard, thin and walker IDs.

        Raises
        ------
        ValueError
            For invalid endpoints, frequency, threshold or interval settings.

        Notes
        -----
        Prefixes use views of the already-read chain. FFTs and marginal
        calculations are repeated for each prefix, so choose a suitable
        frequency for long chains. Invalid nonfinite marginals have no
        median or interval. Finite short or constant marginals still have
        descriptive summaries. The result is independent of scientific
        reconstruction and plotting.
        """
        return prefix_history(self, stops=stops, every=every, tol=tol, credible_levels=credible_levels,
                              interval_method=interval, circular=self._circular(circular), bins=bins)

    def _circular(self, circular: Mapping[str, Circular] | None) -> dict[str, Circular]:
        """Validate explicit periodic conventions against this parameter layout."""
        domains = dict(circular or {})
        if domains.keys() - {p.name for p in self.parameters} or any(
                not isinstance(domain, Circular) for domain in domains.values()):
            raise ValueError("Circular domains must map sampled parameter names to Circular records.")
        return domains

    def summary(
        self, *, estimator: str = "median", estimator_mass: float = .03,
        credible_levels: Sequence[float] = (.68, .997), interval: str = "hdi",
        quantiles: tuple[float, ...] = (.16, .5, .84), circular: Mapping[str, Circular] | None = None,
        bins: int = 64,
    ):
        """Summarize marginals with independently calculated absolute intervals.

        Returns
        -------
        pandas.DataFrame
            Per-parameter mean, standard deviation, median, narrow-HDI mean,
            requested quantiles and estimate. Columns interval_<mass> contain
            tuples of absolute (start, end) bounds, including disjoint regions
            or boundary-crossing circular arcs where selected.
        """
        import pandas as pd

        domains = self._circular(circular)
        if estimator not in {"mean", "median", "marginal_hdi_mean"}:
            raise ValueError(f"Unknown marginal estimator {estimator!r}.")
        levels = tuple(probability(level) for level in credible_levels)
        records = []
        for parameter, values in zip(self.parameters, self.get_chain(flat=True).T, strict=True):
            domain = domains.get(parameter.name)
            stats = marginal(values, mass=estimator_mass, circular=domain, quantiles=quantiles)
            intervals = {f"interval_{level}": credible_interval(values, level, method=interval,
                                                               circular=domain, bins=bins).regions
                         for level in levels}
            records.append({"parameter": parameter.name, "meaning": parameter.meaning, "unit": parameter.unit,
                            "estimate": stats[estimator], **stats, **intervals})
        frame = pd.DataFrame.from_records(records, index="parameter")
        frame.attrs.update(estimator=estimator, estimator_mass=estimator_mass,
                           interval=interval, credible_levels=levels, quantiles=quantiles, bins=bins,
                           circular={name: asdict(domain) for name, domain in domains.items()},
                           parent_selection=self.selection.to_record())
        return frame

    def get_estimate(self, method: str = "marginal_median", *, hdi_mass: float = .03,
                     circular: Mapping[str, Circular] | None = None) -> np.ndarray:
        """Return an estimator vector in canonical order and physical units.

        Joint HDR mean averages the highest-ranked ceil(n * hdi_mass) sampled
        vectors by stored log posterior, resolving ties by step and selected
        walker column order.
        The vector can cross degeneracies, fall outside support or lie between
        modes. Density ranks depend on the sampled coordinates and do not
        measure typicality. Sample maxima are stored draws, not optimizers.
        """
        domains = self._circular(circular)
        chain = self.get_chain(flat=True)
        if method == "max_posterior":
            return chain[np.argmax(self.log_posterior)].copy()
        if method == "max_likelihood":
            if self.log_likelihood is None:
                raise ValueError("Maximum sampled likelihood requires stored likelihood blobs.")
            return chain[np.argmax(self.log_likelihood)].copy()
        if method == "joint_hdr_mean":
            count = max(1, int(np.ceil(len(chain) * probability(hdi_mass))))
            index = np.argsort(-self.log_posterior.ravel(), kind="stable")[:count]
            selected = chain[index]
            return np.array([marginal(selected[:, slot], mass=hdi_mass, circular=domains.get(p.name))["mean"]
                             for slot, p in enumerate(self.parameters)])
        stats_key = {"marginal_mean": "mean", "marginal_median": "median",
                     "marginal_hdi_mean": "marginal_hdi_mean"}.get(method)
        if stats_key is None:
            raise ValueError(f"Unknown estimate method {method!r}.")
        return np.array([marginal(values, mass=hdi_mass, circular=domains.get(p.name))[stats_key]
                         for p, values in zip(self.parameters, chain.T, strict=True)])
