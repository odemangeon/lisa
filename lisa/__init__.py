"""LISA scientific modelling and persisted exploration analysis."""

from importlib import import_module

__version__ = "6.0"
__all__ = ["Posterior"]


def __getattr__(name: str) -> object:
    """Load modelling exports on demand so sample readers need no native models.

    Parameters
    ----------
    name : str
        Public export or legacy registry module name.

    Returns
    -------
    object
        The requested package attribute.

    Raises
    ------
    AttributeError
        If the package has no such export.
    """
    if name == "Posterior":
        from .posterior.core.posterior import Posterior

        globals()[name] = Posterior
        return Posterior
    if name in {"dataset_inst", "prior"}:
        module = import_module(f".setup.{name}", __name__)
        globals()[name] = module
        return module
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
