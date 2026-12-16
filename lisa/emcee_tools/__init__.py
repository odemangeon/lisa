"""emcee tools and the lazily imported configured exploration entry points."""

from importlib import import_module

__all__ = ["Convergence", "ExplorationResult", "explore", "resume"]


def __getattr__(name: str) -> object:
    """Expose the high-level API without adding imports to the legacy driver."""
    if name in __all__:
        return getattr(import_module(".exploration", __name__), name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
