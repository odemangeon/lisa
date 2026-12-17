"""Qualify resolution of the hash-verified single-visit EulerCam fixture."""

from collections.abc import Iterator
from contextlib import chdir, contextmanager
import json
from pathlib import Path
import pickle
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from lisa import Posterior
from lisa.emcee_tools import explore
from lisa.sampling.snapshot import read_snapshot
from lisa.posterior.core.config_file import ConfigFile
from lisa.posterior.core.dataset_and_instrument.dataset import Core_Dataset
from lisa.posterior.core.resolve_run import resolve_run
from lisa.setup.dataset_inst import manager

from .euler_cam import FILES, FREE_NAMES, INSTRUMENTS, _prepare_euler_cam
from .legacy_reference import HERE, REPO


@contextmanager
def _stage() -> Iterator[tuple[Path, dict]]:
    """Stage the existing pinned R03 input without building legacy functions.

    Yields
    ------
    path : Path
        Staged configuration file.
    options : dict
        Original fixture options with scratch paths.
    """
    source = json.loads((HERE / "reference_inputs.json").read_text())["cases"]["wasp-151"]
    selected = {FILES[0]: source["data_sha256"][FILES[0]]}
    with TemporaryDirectory(prefix="lisa-r05-euler-") as directory, chdir(directory):
        yield _prepare_euler_cam("euler-cam-1", dict(source, data_sha256=selected), Path.cwd())


def _append(path: Path, code: str) -> None:
    """Append executable configuration to the staged Python file."""
    with path.open("a") as stream:
        stream.write("\n" + code + "\n")


class ResolveRunTests(unittest.TestCase):
    """Cover the configuration boundary without building an R05 evaluator."""

    def setUp(self) -> None:
        """Refuse unexpected prompts in every resolver and test loader call."""
        prompt = patch("builtins.input", side_effect=AssertionError("Unexpected authoring prompt"))
        self.prompt = prompt.start()
        self.addCleanup(prompt.stop)

    def test_configured_folder_inputs(self) -> None:
        """Keep science and explicit output independent of the legacy lookup folder."""
        with _stage() as (path, _):
            _append(path, "data_folder = 'data'")
            expected = resolve_run(path)
            _append(path, "from pathlib import Path\ndata_folder = Path(data_folder)\ndel run_folder")
            original = path.read_bytes()
            self.assertEqual(resolve_run(path), expected)
            self.assertEqual(path.read_bytes(), original)

            _append(path, "run_folder = Path('data')")
            posterior = Posterior.from_config(path, backend="configured")
            self.assertEqual(posterior.spec, expected)
            output = Path.cwd() / "explicit"
            result = explore(posterior=posterior, output_folder=output, run_name="trial", n_steps=1, seed=42)
            self.assertEqual(result.run, output / "trial")
            self.assertTrue((result.run / "chain.h5").is_file())
            self.assertEqual(read_snapshot(result.run), expected)
            self.assertFalse(Path("data/trial").exists())

    def test_legacy_folder_inputs(self) -> None:
        """Retain required legacy declarations, shared lookup state and directory validation."""
        with _stage() as (path, options):
            for code in ("", "from pathlib import Path\nrun_folder = Path(run_folder)\ndata_folder = Path(data_folder)"):
                _append(path, code)
                legacy = Posterior()
                with manager._isolate_resolution():
                    legacy.configure_posterior(str(path))
                self.assertEqual(legacy.run_folder.path, options["run_folder"])
                self.assertEqual(legacy.dataset_db.data_folder, options["data_folder"])
                self.assertIs(legacy.model.run_folder, legacy.run_folder)
            _append(path, "run_folder = 'missing-directory'")
            with manager._isolate_resolution(), self.assertRaises(ValueError):
                Posterior().configure_posterior(str(path))
            _append(path, "del run_folder")
            with manager._isolate_resolution(), self.assertRaisesRegex(AssertionError, "Unexpected authoring prompt"):
                Posterior().configure_posterior(str(path))

    def test_scientific_configuration(self) -> None:
        """Compare every native column and active prior to the legacy loaders."""
        with _stage() as (path, options):
            original = path.read_bytes()
            reference = Posterior()
            with manager._isolate_resolution():
                reference.configure_posterior(str(path))
            dataset, = reference.dataset_db.get_datasets()
            table = dataset.load_dataset_content()
            with patch.object(Posterior, "create_allfunctions", side_effect=AssertionError("Unexpected generation")):
                spec = resolve_run(path)

            obs, = spec.datasets
            self.assertEqual((spec.object_name, spec.model_category), ("WASP-151", "GravitionalGroups"))
            self.assertEqual((obs.name, obs.filename, obs.object_name, obs.visit),
                             (dataset.dataset_name, FILES[0], "WASP-151", 0))
            self.assertEqual((obs.instrument_category, obs.instrument_name, obs.instrument_model),
                             ("LC", "EulerCam", INSTRUMENTS[0]))
            self.assertEqual([column.name for column in obs.columns], list(table.columns))
            for column in obs.columns:
                np.testing.assert_array_equal(column.values, table[column.name].to_numpy())
                self.assertEqual(column.values.dtype, table[column.name].dtype)
                self.assertFalse(column.values.flags.writeable)
            self.assertEqual((obs.time_column, obs.flux_column, obs.uncertainty_column),
                             ("time", "flux", "flux_err"))
            self.assertEqual(obs.time_reference_days, table.time.min())
            self.assertEqual(obs.exposure_days, options["SuperSamps_LC"][INSTRUMENTS[0]]["exptime"])

            transit = spec.transit
            self.assertEqual((transit.dataset, transit.category, transit.star, transit.planet),
                             (obs.name, "batman", "A", "b"))
            self.assertEqual((transit.orbital_model, transit.transit_model), ("", ""))
            self.assertEqual((transit.eccentricity_format, transit.inclination_format), ("ecosw-esinw", "cosinc"))
            self.assertEqual((transit.use_a_over_r, transit.use_inferior_conjunction), (False, True))
            self.assertEqual(dict(transit.orbital_parameters), {
                "P": "b_P", "tic": "b_tic", "ecosw": "b_ecosw", "esinw": "b_esinw",
                "cosinc": "b_cosinc", "rho": "A_rho",
            })
            self.assertEqual((transit.radius_ratio, spec.calibrations[0].contamination, spec.calibrations[0].flux_offset),
                             ("b_Rrat", "LC_EulerCam_inst0_contam", "LC_EulerCam_inst0_DeltaF"))
            self.assertEqual((transit.limb_darkening_model, transit.limb_darkening_law), ("LDNG", "quadratic"))
            self.assertEqual(transit.limb_darkening_parameters, ("A_LDNG_ldc1", "A_LDNG_ldc2"))
            self.assertEqual((transit.supersampling, transit.batman_options), (1, ()))

            # The required empty GP prior container contributes no parameter or noise term.
            self.assertEqual(options["individual_priors"]["GP1D"], {})
            self.assertEqual((spec.gaussian.dataset, spec.gaussian.instrument_model), (obs.name, INSTRUMENTS[0]))
            self.assertEqual((spec.gaussian.category, spec.gaussian.jitter_parameter, spec.gaussian.jitter_type),
                             ("gaussian", "LC_EulerCam_inst0_jitter", "additive"))
            self.assertFalse(spec.gaussian.log10 or spec.gaussian.use_baluev_factor)
            params = {record.name: record for record in spec.parameters}
            self.assertEqual({name for name, record in params.items() if record.prior}, set(FREE_NAMES))
            units = dict.fromkeys(FREE_NAMES, "dimensionless")
            units.update({"b_P": "day", "b_tic": "day", "A_rho": "solar density",
                          "LC_EulerCam_inst0_jitter": "normalized flux", "LC_EulerCam_inst0_DeltaF": "normalized flux",
                          spec.calibrations[0].contamination: "dimensionless"})
            self.assertEqual({name: record.unit for name, record in params.items()}, units)
            self.assertEqual(params["b_ecosw"].meaning, "Eccentricity times cosine of argument of periastron")
            self.assertEqual(params[spec.calibrations[0].contamination].fixed_value, 0)
            for legacy in reference.model.get_list_params(main=True, free=True, recursive=True):
                prior = params[legacy.full_name].prior
                self.assertEqual(prior.category, legacy.prior_category)
                expected = {key: tuple(value) if isinstance(value, list) else value
                            for key, value in legacy.prior_args.items()}
                self.assertEqual(dict(prior.arguments), expected)
            self.assertEqual(path.read_bytes(), original)
        self.prompt.assert_not_called()

    def test_python_calculations_and_equivalent_resolutions(self) -> None:
        """Resolve data-derived NumPy values, exposures and named model options once per build."""
        with _stage() as (path, options):
            _append(path, f"""
from pathlib import Path
import numpy as np
from lisa.setup.dataset_inst import manager
with Path('executions').open('a') as counter:
    counter.write('executed\\n')
data_folder = 'data'
table = manager.create_dataset(str(Path(data_folder) / l_dataset[0])).load_dataset_content()
individual_priors['planets']['b']['tic']['args']['mu'] = table['time'].to_numpy().min()
jitter_args = individual_priors['instruments']['LC']['EulerCam']['inst0']['jitter']['args']
jitter_args['vmax'] = table['flux_err'].to_numpy().max()
SuperSamps_LC[{INSTRUMENTS[0]!r}] = {{'supersamp': np.int64(3), 'exptime': np.float64(0.002)}}
orbit = orbital_model['b']
orbit['model_definitions']['orbit'] = orbit['model_definitions'].pop('')
orbit['model4instrument'][{INSTRUMENTS[0]!r}] = 'orbit'
transit = transit_model['b']
transit['model_definitions']['primary'] = transit['model_definitions'].pop('')
transit['model4instrument'][{INSTRUMENTS[0]!r}] = 'primary'
transit['model_definitions']['primary']['args'] = {{'TransitModel_kwargs': {{'max_err': 0.1, 'nthreads': 1}}}}
""")
            original = path.read_bytes()
            source_data = Path(options["data_folder"]) / FILES[0]
            table = pd.read_table(source_data, sep=r"\s+")
            observations = source_data.read_bytes()
            registered = manager.get_available_inst_name(inst_cat="LC")
            first = resolve_run(path)
            second = resolve_run(path)
            self.assertEqual(manager.get_available_inst_name(inst_cat="LC"), registered)
            self.assertEqual(first, second)
            self.assertIsNot(first.datasets[0].columns[0].values.base, second.datasets[0].columns[0].values.base)
            self.assertEqual(Path("executions").read_text().splitlines(), ["executed", "executed"])
            records = {record.name: record for record in first.parameters}
            self.assertEqual(dict(records["b_tic"].prior.arguments)["mu"], table.time.min())
            self.assertEqual(dict(records[first.gaussian.jitter_parameter].prior.arguments)["vmax"], table.flux_err.max())
            self.assertEqual(first.datasets[0].exposure_days, 0.002)
            self.assertEqual(first.transit.supersampling, 3)
            self.assertEqual((first.transit.orbital_model, first.transit.transit_model), ("orbit", "primary"))
            self.assertEqual(dict(first.transit.batman_options), {"max_err": 0.1, "nthreads": 1})
            self.assertEqual(path.read_bytes(), original)
            self.assertEqual(source_data.read_bytes(), observations)

    def test_ownership_fixed_values_and_shared_parameters(self) -> None:
        """Keep canonical and local identities while isolating legacy inputs."""
        with _stage() as (path, options):
            first, second = "A_LDNG_ldc1", "A_LDNG_ldc2"
            options["duplicates"] = {first: [second]}
            options["frozen_values"]["LC_EulerCam_inst0_contam"]["value"] = np.float64(0.125)
            original = pickle.dumps(options)
            data = pd.read_table(Path(options["data_folder"]) / FILES[0], sep=r"\s+")
            data["inst_flag"] = np.zeros(len(data), dtype=np.int64)
            data["airmass"] = np.linspace(1.0, 1.5, len(data))
            saved = data.copy(deep=True)
            with (patch.object(ConfigFile, "_read_configfile", return_value=options) as execute,
                  patch.object(Core_Dataset, "load_dataset_content", return_value=data) as load):
                spec = resolve_run(path)
            execute.assert_called_once()
            load.assert_called_once()
            self.assertEqual(pickle.dumps(options), original)
            pd.testing.assert_frame_equal(data, saved)
            params = {record.name: record for record in spec.parameters}
            self.assertEqual(spec.transit.limb_darkening_parameters, (first, second))
            self.assertEqual(params[first].canonical_name, first)
            self.assertEqual(params[second].canonical_name, first)
            self.assertIsNone(params[second].prior)
            self.assertEqual(params[spec.calibrations[0].contamination].fixed_value, 0.125)
            self.assertIsNone(params[spec.calibrations[0].contamination].prior)
            options["individual_priors"]["stars"]["A"]["rho"]["args"]["lims"][0] = 100
            data.iloc[0, :] = 999
            self.assertEqual(dict(params["A_rho"].prior.arguments)["lims"], (0, 2))
            for column in spec.datasets[0].columns:
                np.testing.assert_array_equal(column.values, saved[column.name].to_numpy())

    def test_pickle_and_fresh_process_without_sources(self) -> None:
        """Consume the same scientific records without the config, data or prompts."""
        with _stage() as (path, options):
            _append(path, "individual_priors['planets']['b']['tic']['args']['mu'] = 57741.125")
            spec = resolve_run(path)
            payload = pickle.dumps(spec)
            data_path = Path(options["data_folder"]) / FILES[0]
        self.assertFalse(path.exists() or data_path.exists())
        self.assertEqual(pickle.loads(payload), spec)
        with TemporaryDirectory(prefix="lisa-r05-consumer-") as directory:
            child = subprocess.run(
                [sys.executable, "-c", """
from pathlib import Path
import pickle
import sys
from unittest.mock import patch

sys.path.insert(0, sys.argv[1])
from lisa.posterior.core.config_file import ConfigFile
from lisa.posterior.core.dataset_and_instrument.dataset import Core_Dataset

unexpected = AssertionError("Unexpected I/O during RunSpec consumption")
with (patch("builtins.input", side_effect=unexpected),
      patch("runpy.run_path", side_effect=unexpected),
      patch.object(ConfigFile, "_read_configfile", side_effect=unexpected),
      patch.object(Core_Dataset, "load_dataset_content", side_effect=unexpected)):
    spec = pickle.load(sys.stdin.buffer)
    observation, = spec.datasets
    assert (observation.instrument_model, observation.visit) == ("LC_EulerCam_inst0", 0)
    assert observation.columns[0].values.min() == observation.time_reference_days
    assert not observation.columns[0].values.flags.writeable
    assert spec.transit.limb_darkening_law == "quadratic"
    assert spec.gaussian.jitter_type == "additive"
    assert dict(next(p.prior.arguments for p in spec.parameters if p.name == "b_tic"))["mu"] == 57741.125
    assert list(Path.cwd().iterdir()) == []
    pickle.dump(spec, sys.stdout.buffer)
""", str(REPO)],
                input=payload, cwd=directory, capture_output=True, timeout=60, check=False,
            )
        self.assertEqual(child.returncode, 0, child.stderr.decode())
        restored = pickle.loads(child.stdout)
        self.assertEqual(restored, spec)
        with self.assertRaises(ValueError):
            restored.datasets[0].columns[0].values.setflags(write=True)

    def test_progressive_authoring_remains_available(self) -> None:
        """Use the public authoring flow to append a missing joint-prior section."""
        with _stage() as (path, _):
            original = path.read_text().replace("joint_priors = {}\n", "")
            self.assertNotEqual(original, path.read_text())
            path.write_text(original)
            with manager._isolate_resolution(), patch("builtins.input", return_value="") as author:
                Posterior().configure_posterior(str(path))
            author.assert_called_once()
            self.assertTrue(path.read_text().startswith(original))
            self.assertIn("joint_priors = {}", path.read_text())
            self.assertEqual(resolve_run(path).gaussian.category, "gaussian")

    def test_unsupported_and_incomplete_configs(self) -> None:
        """Fail at the resolver boundary with a named feature or missing section."""
        cases = (
            ("del joint_priors", "Missing required configuration section 'jointpriors'"),
            ("individual_priors.pop('GP1D')", "GP1D"),
            ("individual_priors['GP1D']['g'] = {}", "empty individual_priors"),
            ("data_folder = 'no-such-directory'", "data_folder does not exist"),
            ("l_dataset *= 2", "unique observation identities"),
            ("d_noise_model_def['LC']['EulerCam']['inst0'] = 'GP1D'", "requires Gaussian noise"),
            (f"gaussian_models[{INSTRUMENTS[0]!r}]['args']['jitter_type'] = 'multiplicative'", "additive, linear"),
            ("phasecurve_model['b']['do'] = True", "active phasecurve_model"),
            ("assert 'sinkid_file_config' in globals()\nphasecurve_model['b']['do'] = True",
             "active phasecurve_model"),
            ("decorrelation_likelihood_LC['do'] = True", "active decorrelation_likelihood_LC"),
            ("transit_model['b']['model_definitions']['']['other_option'] = 1", "other_option.*transit_model"),
            (f"polynomial_model_LC[{INSTRUMENTS[0]!r}]['order'] = 1", "finite tref"),
            ("joint_priors['joint'] = {}", "does not support joint_priors"),
            ("d_inst_model_def['LC']['EulerCam'] = {'1': 'inst0'}", "set of dataset numbers"),
            ("duplicates = {'b_ecosw': ['b_esinw'], 'b_esinw': ['b_cosinc']}", "one canonical source"),
        )
        with _stage() as (path, _):
            base = path.read_text()
            for code, message in cases:
                with self.subTest(code=code):
                    source = base + "\n" + code + "\n"
                    path.write_text(source)
                    with self.assertRaisesRegex(ValueError, message):
                        resolve_run(path)
                    self.assertEqual(path.read_text(), source)
                    self.assertFalse(Path("no-such-directory").exists())
            with self.assertRaisesRegex(FileNotFoundError, "Configuration file not found"):
                resolve_run(path.with_name("missing.py"))
        self.prompt.assert_not_called()

    def test_registry_prerequisites_and_first_use(self) -> None:
        """Distinguish an empty registry from first use of an ordinary new instrument."""
        with _stage() as (path, _), manager._isolate_resolution():
            lc_class = manager.get_inst_subclass("LC")
            dataset_class = manager.get_dataset_subclass("LC")
            available, *_ = manager.get_available_inst_name(inst_cat="LC")
            known_instrument = manager.get_inst(available, inst_cat="LC")
            manager._reset_manager()
            with self.assertRaisesRegex(ValueError, "LC dataset registry is uninitialized"):
                resolve_run(path)
            manager.add_available_inst_cat(lc_class, dataset_class)
            with self.assertRaises(KeyError):
                Posterior().configure_posterior(str(path))
            with self.assertRaisesRegex(ValueError, "LC dataset registry has no instrument entries"):
                resolve_run(path)
            manager.add_available_inst(known_instrument)
            self.assertEqual(resolve_run(path).datasets[0].instrument_name, "EulerCam")
            self.assertEqual(manager.get_available_inst_name(inst_cat="LC"), [available])
            _append(path, "individual_priors.pop('GP1D')")
            with self.assertRaises(ValueError):
                resolve_run(path)
            self.assertEqual(manager.get_available_inst_name(inst_cat="LC"), [available])
        self.prompt.assert_not_called()
