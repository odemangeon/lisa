"""Edit the science and sampler paths for a guarded local exploration."""

from contextlib import chdir
from pathlib import Path

from emcee.moves import DEMove, DESnookerMove

from lisa import Posterior
from lisa.emcee_tools import explore, resume


CONFIGURATION = Path("config_file.py").resolve()
OUTPUT_FOLDER = Path("explorations").resolve()
RUN_NAME = "photometry"
TARGET_STEPS = 100
WORKERS = 0


def main() -> None:
    """Start an independent configured run or bring it to the target length."""
    run = OUTPUT_FOLDER / RUN_NAME
    if run.is_dir():
        result = resume(run, target_steps=TARGET_STEPS, n_workers=WORKERS, progress=True)
    else:
        with chdir(CONFIGURATION.parent):
            posterior = Posterior.from_config(CONFIGURATION, backend="configured")
        result = explore(
            posterior=posterior,
            output_folder=OUTPUT_FOLDER,
            run_name=RUN_NAME,
            walkers_per_parameter=4,
            n_steps=TARGET_STEPS,
            moves=[(DEMove(), .8), (DESnookerMove(), .2)],
            # initialize_from={"run": OUTPUT_FOLDER / "burnin", "method": "posterior_samples",
            #                  "discard": 2500, "thin": 10},
            # initialization_overrides={"b_A": {"mu": 100e-6, "sigma": 20e-6}},
            n_workers=WORKERS,
            store_blobs=True,
            seed=42,
            emcee_sample_kwargs={"tune": True},
            progress=True,
            source_script=Path(__file__),
        )
    print(f"{result.run}: {result.committed_steps} steps ({result.stopping_reason})")


if __name__ == "__main__":
    main()
