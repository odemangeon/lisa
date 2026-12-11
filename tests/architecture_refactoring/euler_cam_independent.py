"""Complement the R03 fixtures with independent visit offsets and jitters."""

from collections.abc import Iterator
from contextlib import contextmanager
from copy import deepcopy
import json
from pathlib import Path
from pprint import pformat

from lisa import Posterior

from .euler_cam import FILES, INSTRUMENTS, _prepare_euler_cam, nominal_points
from .legacy_reference import HERE, open_reference


OFFSETS = tuple(f"{name}_DeltaF" for name in INSTRUMENTS)
JITTERS = tuple(f"{name}_jitter" for name in INSTRUMENTS)


def _prepare_independent(case: str, fixture: dict, scratch: Path) -> tuple[Path, dict]:
    """Stage two R03 visits with explicit independent nuisance priors.

    Parameters
    ----------
    case : str
        Derived label supplied by the reference loader.
    fixture : dict
        Pinned WASP-151 manifest restricted to the two EulerCam files.
    scratch : Path
        Working directory for the verified inputs and configuration.

    Returns
    -------
    path : Path
        Staged configuration for the existing Python front end.
    options : dict
        R03 two-visit settings with both nuisance aliases removed and each
        visit assigned its own normal offset and uniform jitter prior.
    """
    path, options = _prepare_euler_cam(case, fixture, scratch)
    for name in (OFFSETS[0], JITTERS[0]):
        options["duplicates"].pop(name)
    priors = options["individual_priors"]["instruments"]["LC"]["EulerCam"]
    for name in ("DeltaF", "jitter"):
        priors["inst1"][name] = deepcopy(priors["inst0"][name])
    path.write_text("".join(f"{key} = {pformat(value, sort_dicts=False)}\n" for key, value in options.items()))
    return path, options


@contextmanager
def open_euler_cam_independent() -> Iterator[tuple[Posterior, dict, dict]]:
    """Build the two-visit independent-nuisance reference in scratch.

    Yields
    ------
    posterior : Posterior
        Legacy functions with blob output and observations accessible for
        the context lifetime.
    options : dict
        Staged current-syntax configuration.
    ingestion : dict
        Public-reader metadata by filename.

    Notes
    -----
    The legacy reference context temporarily changes the process working
    directory. Use it serially or in a separate process.
    """
    source = json.loads((HERE / "reference_inputs.json").read_text())["cases"]["wasp-151"]
    selected = {name: source["data_sha256"][name] for name in FILES}
    with open_reference("euler-cam-independent", dict(source, data_sha256=selected),
                        prepare=_prepare_independent) as run:
        yield run


def independent_points() -> dict[str, dict[str, float]]:
    """Extend the R03 named orbital points with distinct second-visit nuisances.

    Returns
    -------
    dict
        Named circular and eccentric points. Both visit offsets and jitters
        are in normalized flux. Visit 0 retains the original R03 values.
    """
    return {name: dict(point, **{OFFSETS[1]: point[OFFSETS[0]] + 0.003,
                                JITTERS[1]: point[JITTERS[0]] + 0.001})
            for name, point in nominal_points().items()}
