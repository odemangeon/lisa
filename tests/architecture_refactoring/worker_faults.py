"""Fault injectors that a ready spawn worker can load without the test fixtures."""

import os


def exit_worker(theta: object) -> float:
    """Lose an active mapped task by terminating its process immediately."""
    os._exit(73)
