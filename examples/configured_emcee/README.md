# Configured photometry example

Edit the paths and sampler settings in [the exploration script](explore_photometry.py), then run it from your configured LISA environment. A repeat invocation brings the existing run to the target length. Change the run name or output parent to start a new trajectory. Leave the guarded main entry point in place for spawn execution.

Open [the analysis notebook](analyze_photometry.ipynb) and set `RUN_PATH`. Inspect the traces and choose burn-in and thinning before interpreting the summaries. The notebook reads the embedded science, calculates component models and stores the explicit sample selection and figures in its named analysis directory. Choose a new name for each separate analysis or set `overwrite=True` deliberately.

The example uses a current configured photometry model and emcee 3.1.6. Ensure NumPy, h5py, SciPy, batman, Matplotlib, pandas, xarray, ArviZ and corner are available for the respective exploration and analysis steps. See [the complete format and recovery limits](../../docs/architecture_refactoring/B3A.md).
