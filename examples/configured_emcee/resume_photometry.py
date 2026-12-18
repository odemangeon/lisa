"""Extend an existing configured run from a guarded, separate interpreter."""

import argparse
from pathlib import Path

from lisa.emcee_tools import resume


def main() -> None:
    """Read the continuation options and extend the run to the requested target."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="Existing exploration directory.")
    parser.add_argument("--target-steps", type=int, required=True, help="Cumulative committed iteration target.")
    parser.add_argument("--n-workers", type=int, default=0, help="Spawn process count (zero for serial).")
    args = parser.parse_args()
    result = resume(args.run, target_steps=args.target_steps, n_workers=args.n_workers, progress=True)
    print(f"{result.run}: {result.committed_steps} steps ({result.stopping_reason})")


if __name__ == "__main__":
    main()
