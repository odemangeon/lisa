"""Run the legacy emcee template or explicitly select configured exploration."""
import argparse
import json

from loguru import logger
from math import ceil
from os.path import join

from scipy.optimize import minimize
from numpy import load, zeros_like
from numpy.random import default_rng

from tqdm import tqdm

import emcee
from emcee import EnsembleSampler
from emcee.backends import HDFBackend

# If needed, add lisa folder to the python path here
# lisa_folder = ".."  # Change this if needed
# if lisa_folder not in sys.path:
#     sys.path.append(lisa_folder)

import lisa.posterior.core.posterior as cpost
import lisa.emcee_tools.emcee_tools as et
from lisa.tools.output_folders import get_def_output_folders

###############################
## Definition of the parameters
###############################
obj_name = "target_name"  # Change

run_name = "burninrun"  # Change extension to add at the end (before .pk) of the name of the pickle files to save the exploration.

with_blobs = True

# Pre-minimisation parameters
do_preminimization = False
N_maxiter_preminimization = 1000
xtol_preminimization = 1e-12

##################
# emcee parameters
##################
nwalker_fact = 4  # The number of walkers will be equal to nwalker_fact * nb of free parameters
nsteps_MCMC = 50000  # Number of steps per walker
moves = None # Default: None, ex: [(emcee.moves.DEMove(), 0.8), (emcee.moves.DESnookerMove(), 0.2)]. If you want to use a different move than the default one like. See https://emcee.readthedocs.io/en/stable/user/moves/ and https://emcee.readthedocs.io/en/stable/tutorials/moves/#moves

check_convergence_every = None  # If different from None and > 0, emcee will check the autocorrelation step scale of the chain every 'check_convergence_every' steps
ntau = 100  # If the length of the chain is higher than ntau * autocorrelation step scale of the chains than the emcee exploration will be stopped (even if nsteps_MCMC is not yet reached)
tol = 0.01  # Relative precision on the computation of the autocorrelation timescale required for the emcee exploration to stop

sample_kwargs: dict= {'tune': True} # Additional arguments to pass to the sample function of emcee: https://emcee.readthedocs.io/en/stable/user/sampler/#emcee.EnsembleSampler.sample

backend_filename = f"{obj_name}_Emcee.h5"  # If backend is different than None than the emcee exploration will be saved to file

cluster = False  # If you run this code on a cluster (not in ipython) change to True

####################################################
# Parameters for the initial position of the walkers
####################################################

# Distribution for the choice of initial parameter values. For now you can only specify gaussian distributions
# Format {"<param_name>": {"mu": <mu_value>, "sigma": <sigma_value>}}
# This superseed the distribution inferred from a previous run (load_from_pickle = True below)
init_distrib: dict = {}

# If you already run a first MCMC and extracted fitted values, you can use them to draw the initial
# values for a new MCMC run
load_fitted_values_from_previous_run_analysis = False
previous_run_name = None
extension_analysis = None

# Restart from previous backended run
restart_run = False
run_name_for_last_state = "burninrun"  # Name of the run to restart from

##########################
## Execution of the script
##########################

def _run_legacy(config_path: str) -> None:
    """Run the existing legacy template with its editable settings."""
    global last_state, sinkid_file_explore
    output_folders = get_def_output_folders()
    ## logger
    if 'sinkid_file_explore' not in globals():
        sinkid_file_explore = logger.add(join(output_folders['log'], 'exploration.log'), level='DEBUG')

    logger.info("########\nNew EMCEE EXPLORATION")

    logger.info("Creating Posterior instance")
    post_instance = cpost.Posterior()

    logger.info("Setting-up Posterior.")
    post_instance.configure_posterior(path_config_file=config_path)  # Change if needed by the name you gave or want to give to your dataset file.

    logger.info("Creating all functions (priors, likelihoods, posteriors)")
    post_instance.create_allfunctions(with_blobs=with_blobs)
    l_param_name = post_instance.lnposteriors.dataset_db["all"].param_model_names_list
    # Save the list of parameter names in a json file
    with open(join(output_folders["pickles_explore"], f"{obj_name}_param_names.json"), "w") as file:
        json.dump(l_param_name, file)

    logger.info("Getting Emcee sampler inputs")
    lnpostfn = post_instance.lnposteriors.dataset_db["all"].function
    lnpriorfn = post_instance.lnpriors.dataset_db["all"].function
    lnlikefn = post_instance.lnlikelihoods.dataset_db["all"].function
    ndim = len(post_instance.lnposteriors.dataset_db["all"].param_model_names_list)
    logger.info(f"Number of free parameters (ndim) = {ndim}")
    nwalkers = ceil(int(ndim * nwalker_fact) / 2) * 2  # To get an even number of walkers
    logger.info(f"Number of Emcee walkers (nwalkers) = {nwalkers}")


    if backend_filename is not None:
        logger.info("Creating backend for Emcee sampler")
        backend_filepath = join(output_folders["pickles_explore"], backend_filename)
        backend = HDFBackend(filename=join(output_folders["pickles_explore"], backend_filename), name=run_name)

    if not(restart_run):
        try:
            n_iter = backend.get_log_prob().shape[0]
        except AttributeError:
            n_iter = 0
            y_or_n = "y"
        if n_iter > 0:
            y_or_n = input(f"WARNING: the backend file {backend_filepath} already exists with a run called {run_name} containing {n_iter} iterations. Do you really want to reset the backend it? (y/n)")
        if y_or_n == "y":
            backend.reset(nwalkers=nwalkers, ndim=ndim)
        else:
            raise ValueError(f"Backend file {backend_filepath} already exists with a run called {run_name} containing {n_iter} iterations and you indicated that you didn't want to reset it. Use restart_run = True.")
        logger.info("Backend reset")

        logger.info("Creating initial value")
        if load_fitted_values_from_previous_run_analysis:
            logger.info(f"Loading fitted parameter values from analysis {extension_analysis} of previous run {previous_run_name}")
            fitted_values_dic, fitted_values_sec_dic, df_fittedval = et.load_chain_analysis(obj_name, extension_analysis=extension_analysis,
                                                                                            folder=output_folders["pickles_analyze"])
            init_distrib_frompreviousfit = et.get_init_distrib_from_fitvalues(fitted_values=df_fittedval)
        else:
            init_distrib_frompreviousfit = {}
        init_distrib_final = init_distrib_frompreviousfit.copy()
        if len(init_distrib) > 0:
            logger.info(f"Setting initial distributions according to user input for parameters: {list(init_distrib.keys())}")
            init_distrib_final.update(init_distrib)
        set_prior_distrib = set(l_param_name) - set(init_distrib_final.keys())
        if len(set_prior_distrib) > 0:
            logger.info(f"Setting the initial distribution of the following parameters to the prior distribution: {set_prior_distrib}")
        p0 = et.generate_random_init_pos(nwalker=nwalkers, post_instance=post_instance, init_distrib=init_distrib_final)
        logger.info(f"Created initial values")

        if not load_fitted_values_from_previous_run_analysis and do_preminimization:
            logger.info("Performing AMOEBA minimization")
            initial_state = zeros_like(p0)

            if with_blobs:
                def lnpostfnminus(p):
                    return -lnpostfn(p)[0]
            else:
                def lnpostfnminus(p):
                    return -lnpostfn(p)

            for ii in tqdm(range(nwalkers)):
                res = minimize(lnpostfnminus, p0[ii, :], method='nelder-mead', options={'xatol': xtol_preminimization,
                                                                                        'disp': True, 'maxiter': N_maxiter_preminimization})
                initial_state[ii, :] = res["x"]
        else:
            initial_state = p0
    else:
        logger.info(f"Restarting from previous run: {run_name_for_last_state}")
        if 'last_state' in globals():
            initial_state = last_state
        else:
            if run_name_for_last_state != run_name:
                initial_state = HDFBackend(filename=join(output_folders["pickles_explore"], backend_filename), name=run_name_for_last_state).get_last_sample()
            else:
                initial_state = backend.get_last_sample()

    logger.info("Creating Emcee sampler")
    if with_blobs:
        blobs_dtype = et.default_blobs_dtype
    else:
        blobs_dtype = None
    sampler = EnsembleSampler(nwalkers=nwalkers, ndim=ndim, log_prob_fn=lnpostfn, moves=moves, backend=backend, blobs_dtype=blobs_dtype)

    logger.info("Performing Emcee exploration")
    last_state = et.explore(sampler=sampler, initial_state=initial_state, nsteps=nsteps_MCMC,
                            check_convergence_every=check_convergence_every, ntau=ntau, tol=tol,
                            sample_kwargs=sample_kwargs,
                            )


def _unique_json_object(items: list[tuple[str, object]]) -> dict[str, object]:
    """Decode a JSON object while rejecting duplicate names or arguments.

    Parameters
    ----------
    items : list of tuple
        Ordered key and value pairs from the JSON decoder.

    Returns
    -------
    dict
        The decoded object.

    Raises
    ------
    ValueError
        If an object has duplicate keys.
    """
    result = {}
    for key, value in items:
        if key in result:
            raise ValueError(f"Duplicate initialization key {key!r}.")
        result[key] = value
    return result


def main(argv: list[str] | None = None) -> None:
    """Select the legacy template or run a guarded configured exploration.

    Parameters
    ----------
    argv : list of str or None, optional
        Command-line arguments. Omission uses the process arguments.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--backend", choices=("legacy", "configured"), default="legacy")
    parser.add_argument("--config", default="config_file.py", help="Executable LISA configuration.")
    parser.add_argument("--chain", help="Configured HDF5 output or restart path.")
    start = parser.add_mutually_exclusive_group()
    start.add_argument("--positions", help="New-run NPZ with float64 positions and ordered parameter_names.")
    start.add_argument("--walkers", type=int, help="New-run walker count for automatic initialization.")
    start.add_argument("--restart", action="store_true", help="Resume a configured chain from its last saved step.")
    parser.add_argument("--init-seed", type=int, help="Automatic placement seed (default: system entropy).")
    parser.add_argument("--init-overrides", help="JSON mapping canonical free names to Gaussian mu and sigma.")
    parser.add_argument("--init-max-attempts", type=int, help="Total placement draw budget (default: 100 per walker).")
    parser.add_argument("--steps", type=int, help="Positive number of configured iterations to save.")
    parser.add_argument("--seed", type=int, help="Sampler seed for a configured new run.")
    parser.add_argument("--mode", choices=("scalar", "blobs"), help="Configured posterior mode (default: scalar).")
    parser.add_argument("--workers", type=int, help="Configured worker count (default: 0 for serial).")
    parser.add_argument("--startup-timeout", type=float, help="Configured spawn readiness deadline (default: 60 s).")
    parser.add_argument("--batch-timeout", type=float, help="Optional configured spawn map deadline in seconds.")
    parser.add_argument("--run-name", help="Configured HDF5 group (default: mcmc).")
    args = parser.parse_args(argv)
    init_options = (args.init_seed, args.init_overrides, args.init_max_attempts)
    if args.backend == "legacy":
        if args.restart or any(value is not None for value in (args.chain, args.positions, args.walkers,
                                                               args.steps, args.seed, *init_options,
                                                               args.mode, args.workers, args.startup_timeout,
                                                               args.batch_timeout, args.run_name)):
            parser.error("Configured exploration options require --backend configured.")
        _run_legacy(args.config)
        return
    if args.chain is None or args.steps is None:
        parser.error("Configured exploration requires --chain and --steps.")
    if args.restart and args.seed is not None:
        parser.error("Configured restart restores positions and seed state from HDF5.")
    if not args.restart and args.positions is None and args.walkers is None:
        parser.error("A configured new run requires --positions or --walkers.")
    if args.walkers is None and any(value is not None for value in init_options):
        parser.error("Initialization options require --walkers.")
    if args.init_seed is not None and args.init_seed < 0:
        parser.error("--init-seed must be a nonnegative integer.")

    from lisa.emcee_tools.configured_exploration import explore_configured
    from lisa.posterior.core.resolve_run import resolve_run

    positions = names = None
    if args.positions is not None:
        try:
            with load(args.positions, allow_pickle=False) as archive:
                positions = archive["positions"]
                ordered_names = archive["parameter_names"]
        except (OSError, ValueError, TypeError, KeyError) as exc:
            parser.error(f"Cannot read positions NPZ {args.positions!r}: {exc}")
        if ordered_names.ndim != 1 or ordered_names.dtype.kind != "U":
            parser.error("parameter_names must be a one-dimensional Unicode string array.")
        names = ordered_names.tolist()
    overrides = None
    if args.init_overrides is not None:
        try:
            with open(args.init_overrides, encoding="utf-8") as source:
                overrides = json.load(source, object_pairs_hook=_unique_json_object)
            if not isinstance(overrides, dict):
                raise ValueError("Expected an object mapping parameter names to mu and sigma.")
        except (OSError, ValueError) as exc:
            parser.error(f"Cannot read initialization overrides {args.init_overrides!r}: {exc}")
    explore_configured(
        resolve_run(args.config), args.chain, nsteps=args.steps, positions=positions,
        parameter_names=names, nwalkers=args.walkers, init_overrides=overrides,
        init_rng=default_rng(args.init_seed) if args.walkers is not None else None,
        init_max_attempts=args.init_max_attempts, seed=args.seed, mode=args.mode or "scalar", moves=moves,
        workers=0 if args.workers is None else args.workers, batch_timeout=args.batch_timeout,
        startup_timeout=60.0 if args.startup_timeout is None else args.startup_timeout,
        run_name=args.run_name or "mcmc", restart=args.restart, progress=True,
    )


if __name__ == "__main__":
    main()
