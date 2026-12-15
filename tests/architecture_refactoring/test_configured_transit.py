"""Qualify the configured batman component against generated EulerCam transits."""

from collections.abc import Mapping
from dataclasses import replace
from pathlib import Path
import pickle
import unittest
from unittest.mock import patch

import batman
from batman import transitmodel
import numpy as np
from numpy.typing import NDArray

from lisa import Posterior
from lisa.posterior.core.config_file import ConfigFile
from lisa.posterior.core.dataset_and_instrument.dataset import Core_Dataset
from lisa.posterior.core.parameter_layout import ParameterLayout
from lisa.posterior.core.resolve_run import resolve_run
from lisa.posterior.core.run_spec import ObservationColumn
from lisa.posterior.exoplanet.model.gravgroup import configured_transit
from lisa.posterior.exoplanet.model.gravgroup.configured_transit import BatmanTransit, build_transit
from lisa.setup.dataset_inst import manager
from lisa.tools.function_from_text_toolbox import FunctionBuilder

from .comparison import Probe, Tolerance, assert_matches, capture
from .euler_cam import nominal_points, open_euler_cam
from .euler_cam_independent import open_euler_cam_independent
from .transit_reference import observed_transit


_BASE = nominal_points()["eccentric"]
_UNITS = {"b_P": "day", "b_tic": "day", "A_rho": "solar density"}
_PERTURBATIONS = {
    "period": {"b_P": _BASE["b_P"] + 0.0007},
    "epoch": {"b_tic": _BASE["b_tic"] + 0.003},
    "density": {"A_rho": _BASE["A_rho"] + 0.15},
    "inclination": {"b_cosinc": _BASE["b_cosinc"] + 0.01},
    "radius": {"b_Rrat": _BASE["b_Rrat"] + 0.007},
    "linear LD": {"A_LDNG_ldc1": _BASE["A_LDNG_ldc1"] - 0.2},
    "quadratic LD": {"A_LDNG_ldc2": _BASE["A_LDNG_ldc2"] - 0.19},
    "unequal eccentricity in quadrant III": {"b_ecosw": -0.15, "b_esinw": -0.08},
}


def _local(transit: BatmanTransit, point: Mapping[str, float]) -> NDArray[np.float64]:
    """Pack named physical values in the configured transit's local order.

    Parameters
    ----------
    transit : BatmanTransit
        Evaluator supplying canonical metadata.
    point : mapping of str to float
        Named coordinates in the physical units in that metadata.

    Returns
    -------
    ndarray, shape (len(transit.projection.free_parameters),), dtype float64
        Local free coordinates.
    """
    return np.array([point[record.name] for record in transit.projection.free_parameters], dtype=np.float64)


def _assert_parity(posterior: Posterior, transit: BatmanTransit,
                   points: Mapping[str, dict[str, float]],
                   fixed_in_candidate: tuple[str, ...] = ()) -> dict[str, NDArray[np.float64]]:
    """Compare component values by named physical coordinates and return predictions.

    Parameters
    ----------
    posterior : Posterior
        Configured legacy model with its observations accessible.
    transit : BatmanTransit
        Resolved evaluator for the same dataset.
    points : mapping
        Labels to named values in native days, solar density or
        dimensionless units.
    fixed_in_candidate : tuple of str, optional
        Inputs supplied as fixed constants in the candidate and as named
        coordinates in the legacy component. Their values must match.

    Returns
    -------
    dict
        Candidate outputs by point. The comparison checks metadata, shape,
        finite masks and normalized flux at the approved model tolerance.
    """
    legacy = observed_transit(posterior, transit.dataset_name)
    old = Probe(tuple((name, _UNITS.get(name, "dimensionless")) for name in legacy.param_model_names_list),
                legacy.function, Tolerance.MODEL)
    new = Probe(tuple((record.name, record.unit) for record in transit.projection.free_parameters),
                transit, Tolerance.MODEL)
    np.testing.assert_array_equal(transit.times, legacy.function.__globals__["t"])
    predictions = {}
    for label, point in points.items():
        expected = capture({"transit": old}, point)
        actual = capture({"transit": new}, point)
        if fixed_in_candidate:
            observation = expected["transit"]
            asserted_fixed = {record.name: record.fixed_value for record in transit.projection.requirements
                              if record.name in fixed_in_candidate}
            np.testing.assert_equal(asserted_fixed, {name: point[name] for name in fixed_in_candidate})
            expected["transit"] = replace(
                observation, parameters=tuple(p for p in observation.parameters if p[0] not in fixed_in_candidate),
            )
        assert_matches(expected, actual)
        predictions[label] = actual["transit"].value
    return predictions


class ConfiguredTransitTests(unittest.TestCase):
    """Cover the resolved transit's scientific conventions and state lifetime."""

    def test_named_scientific_parity_on_all_fixture_visits(self) -> None:
        """Exercise all EulerCam layouts and perturb each varying orbital or LD input."""
        points = nominal_points()
        points.update({name: dict(_BASE, **change) for name, change in _PERTURBATIONS.items()})
        cases = {"A": open_euler_cam(1), "B": open_euler_cam(2), "C": open_euler_cam_independent()}
        self.assertNotEqual(_BASE["b_ecosw"], _BASE["b_esinw"])
        for case, context in cases.items():
            with self.subTest(case=case), context as (legacy, _, _):
                spec = resolve_run(legacy.config_file.path)
                layout = ParameterLayout(spec.parameters)
                for dataset, definition in zip(spec.datasets, spec.transits, strict=True):
                    with self.subTest(visit=dataset.visit):
                        model = build_transit(dataset, definition, layout)
                        expected = observed_transit(legacy, dataset.name)
                        names = tuple(record.name for record in model.projection.free_parameters)
                        self.assertEqual(len(names), 9)
                        self.assertNotEqual(names, tuple(expected.param_model_names_list))
                        self.assertEqual(model.times.size, (148, 177)[dataset.visit])
                        output = _assert_parity(legacy, model, points)
                        for label, prediction in output.items():
                            self.assertEqual(prediction.shape, model.times.shape)
                            self.assertEqual(prediction.dtype, np.dtype(np.float64))
                            self.assertEqual(float(np.max(prediction)), 0.0)
                            self.assertLess(float(np.min(prediction)), -0.001)
                            if label != "eccentric":
                                self.assertGreater(float(np.max(np.abs(prediction - output["eccentric"]))), 1e-7)

    def test_exposure_integration_on_dense_nonmonotonic_grid(self) -> None:
        """Compare ingress and egress, paired native grids and exposure averaging."""
        point = nominal_points()["circular"]
        with open_euler_cam(1) as (original, options, _):
            data, = original.dataset_db.get_datasets()
            table = data.load_dataset_content()
            dense = point["b_tic"] + np.linspace(-0.15, 0.15, len(table))
            table["time"] = np.roll(dense, 19)
            table.to_csv(Path(options["data_folder"]) / data.filename, sep="\t", index=False)

            path = Path(original.config_file.path)
            with path.open("a") as source:
                source.write("\nSuperSamps_LC['LC_EulerCam_inst0']['supersamp'] = 7\n"
                             "transit_model['b']['model_definitions']['']['args'] = "
                             "{'TransitModel_kwargs': {'nthreads': 1, 'max_err': 0.1}}\n")
            legacy = Posterior()
            legacy.configure_posterior(str(path))
            spec = resolve_run(path)
            dataset, = spec.datasets
            layout = ParameterLayout(spec.parameters)
            integrated = build_transit(dataset, spec.transit, layout)
            result = _assert_parity(legacy, integrated, {"dense": point})["dense"]

            instant_definition = replace(spec.transit, supersampling=1)
            instant = build_transit(dataset, instant_definition, layout)
            instantaneous = instant(_local(instant, point))
            self.assertTrue(np.any(np.diff(integrated.times) < 0))
            time_order = np.argsort(integrated.times)
            ordered = result[time_order]
            mid = int(np.argmin(ordered))
            self.assertEqual((ordered[0], ordered[-1]), (0.0, 0.0))
            self.assertLess(float(ordered[mid]), -0.009)
            # Both wings contain nonzero changes and samples shallower than mid-transit.
            self.assertLess(float(np.min(np.diff(ordered[:mid]))), -1e-4)
            self.assertGreater(float(np.max(np.diff(ordered[mid:]))), 1e-4)
            self.assertGreater(float(np.max(np.abs(result - instantaneous))), 1e-4)

            offsets = np.linspace(-dataset.exposure_days / 2, dataset.exposure_days / 2, 7)
            grid = (integrated.times[:, None] + offsets).ravel()
            expanded = replace(dataset, columns=(ObservationColumn(dataset.time_column, grid),))
            subexposures = build_transit(expanded, instant_definition, layout)
            expected = subexposures(_local(subexposures, point)).reshape(len(table), 7).mean(axis=1)
            np.testing.assert_allclose(result, expected, rtol=Tolerance.MODEL.value[0], atol=Tolerance.MODEL.value[1])

    def test_invalid_geometry_and_runtime_error_recovery(self) -> None:
        """Preserve the generated sentinel and distinguish valid missed transits."""
        with open_euler_cam(1) as (legacy, _, _):
            spec = resolve_run(legacy.config_file.path)
            model = build_transit(spec.datasets[0], spec.transit, ParameterLayout(spec.parameters))
            bad = dict(_BASE, A_rho=0.0001)
            miss = dict(_BASE, b_cosinc=0.4)
            outputs = _assert_parity(legacy, model, {"valid": _BASE, "close-orbit": bad, "miss": miss, "recovery": _BASE})
            self.assertTrue(np.isneginf(outputs["close-orbit"]).all())
            np.testing.assert_array_equal(outputs["miss"], np.zeros_like(model.times))
            np.testing.assert_array_equal(outputs["valid"], outputs["recovery"])
            with patch.object(model._model, "light_curve", side_effect=AssertionError("Reached native code")):
                self.assertTrue(np.isneginf(model(_local(model, bad))).all())
            with patch.object(batman.TransitModel, "light_curve", side_effect=RuntimeError("Native error")):
                failed = _assert_parity(legacy, model, {"runtime error": _BASE})["runtime error"]
                self.assertTrue(np.isneginf(failed).all())
            np.testing.assert_array_equal(model(_local(model, _BASE)), outputs["valid"])

            for change in ({"b_ecosw": 1.0, "b_esinw": 0.0}, {"b_cosinc": 1.1},
                           {"b_P": -1.0}, {"A_rho": -0.1}, {"b_tic": np.nan}):
                with self.subTest(change=change), self.assertRaises(ValueError):
                    model(_local(model, dict(_BASE, **change)))
            np.testing.assert_array_equal(model(_local(model, _BASE)), outputs["valid"])

    def test_fixed_and_free_bindings(self) -> None:
        """Qualify fixed converters with mixed and fully fixed parameter vectors."""
        mixed = ("b_P", "A_rho", "b_ecosw", "b_esinw", "b_cosinc")
        for names in (mixed, tuple(name for name in _BASE if "EulerCam" not in name)):
            with self.subTest(fixed=names), open_euler_cam(1) as (fixture, _, _):
                path = Path(fixture.config_file.path)
                values = {name: {"value": _BASE[name], "unit": None} for name in names}
                with path.open("a") as source:
                    source.write(f"\nfrozens += {list(names)!r}\nfrozen_values.update({values!r})\n")
                if names == mixed:
                    legacy = Posterior()
                    legacy.configure_posterior(str(path))
                    reference_extras = ()
                else:
                    # The generated emitter cannot concatenate a numeric fixed
                    # LD value to its source text. Use its free form at the
                    # identical physical values as the all-fixed reference.
                    legacy = fixture
                    reference_extras = names
                spec = resolve_run(path)
                layout = ParameterLayout(spec.parameters)
                with (patch.object(configured_transit, "getaoverr", wraps=configured_transit.getaoverr) as axis,
                      patch.object(configured_transit, "getecc_fast", wraps=configured_transit.getecc_fast) as ecc):
                    model = build_transit(spec.datasets[0], spec.transit, layout)
                    self.assertEqual(len(model.projection.free_parameters), 9 - len(names))
                    values = _assert_parity(legacy, model, {"base": _BASE, "repeat": _BASE}, reference_extras)
                    np.testing.assert_array_equal(values["base"], values["repeat"])
                    model(_local(model, dict(_BASE, b_tic=_BASE["b_tic"] + 0.003)))
                    axis.assert_called_once()
                    ecc.assert_called_once()

    def test_native_updates_cross_visit_and_returned_array_isolation(self) -> None:
        """Check A/B/A and B/A/B with one constructor per evaluator."""
        with open_euler_cam(2) as (legacy, _, _):
            spec = resolve_run(legacy.config_file.path)
        saved = pickle.dumps(spec)
        layout = ParameterLayout(spec.parameters)
        with patch.object(batman, "TransitModel", wraps=batman.TransitModel) as constructor:
            first = build_transit(spec.datasets[0], spec.transits[0], layout)
            independent = build_transit(spec.datasets[0], spec.transits[0], layout)
            second = build_transit(spec.datasets[1], spec.transits[1], layout)

            a = _local(first, _BASE)
            b = _local(first, dict(_BASE, b_P=_BASE["b_P"] + 0.001, b_tic=_BASE["b_tic"] - 0.005))
            c = _local(first, dict(_BASE, A_LDNG_ldc1=0.28, b_Rrat=_BASE["b_Rrat"] + 0.01))
            saved_b = b.copy()
            original = first(a)
            saved_flux = original.copy()
            other_visit = second(a)
            with patch.object(transitmodel._rsky, "_rsky", wraps=transitmodel._rsky._rsky) as geometry:
                ld_radius = first(c)
                np.testing.assert_array_equal(first(a), original)
                geometry.assert_not_called()
                first_b = first(b)
                self.assertEqual(geometry.call_count, 1)
            self.assertGreater(float(np.max(np.abs(ld_radius - original))), 1e-4)
            self.assertGreater(float(np.max(np.abs(first_b - original))), 1e-4)
            np.testing.assert_array_equal(independent(b), first_b)
            np.testing.assert_array_equal(first(a), original)
            np.testing.assert_array_equal(independent(a), original)
            np.testing.assert_array_equal(independent(b), first_b)
            np.testing.assert_array_equal(first(a), original)
            np.testing.assert_array_equal(second(a), other_visit)
            self.assertEqual((original.size, other_visit.size), (148, 177))
            self.assertEqual(constructor.call_count, 3)
        np.testing.assert_array_equal(b, saved_b)
        np.testing.assert_array_equal(original, saved_flux)
        self.assertEqual(pickle.dumps(spec), saved)
        self.assertFalse(first.times.flags.writeable)

    def test_consume_resolved_records_without_configuration_or_registry(self) -> None:
        """Build and evaluate after removing both sources and clearing legacy setup."""
        with open_euler_cam(1) as (legacy, _, _):
            path = Path(legacy.config_file.path)
            spec = pickle.loads(pickle.dumps(resolve_run(path)))
            dataset, = legacy.dataset_db.get_datasets()
            observations = Path(dataset.filepath)
        self.assertFalse(path.exists() or observations.exists())
        unexpected = AssertionError("Unexpected legacy or file access")
        with manager._isolate_resolution():
            manager._reset_manager()
            with (patch.object(ConfigFile, "_read_configfile", side_effect=unexpected),
                  patch.object(Core_Dataset, "load_dataset_content", side_effect=unexpected),
                  patch.object(FunctionBuilder, "get_full_function_text", side_effect=unexpected),
                  patch("builtins.exec", side_effect=unexpected),
                  patch("builtins.open", side_effect=unexpected)):
                model = build_transit(spec.datasets[0], spec.transit, ParameterLayout(spec.parameters))
                values = model(_local(model, _BASE))
            self.assertEqual(manager.get_available_inst_cat(), [])
        self.assertLess(float(values.min()), -0.009)

    def test_unsupported_factory_and_aliased_limb_darkening(self) -> None:
        """Reject unknown families and evaluate aliases using canonical values."""
        with open_euler_cam(1) as (legacy, _, _):
            spec = resolve_run(legacy.config_file.path)
        dataset, = spec.datasets
        layout = ParameterLayout(spec.parameters)
        with self.assertRaisesRegex(ValueError, "Unsupported transit implementation"):
            build_transit(dataset, replace(spec.transit, category="pytransit"), layout)
        first, second = spec.transit.limb_darkening_parameters
        aliased = ParameterLayout(replace(p, canonical_name=first, prior=None) if p.name == second else p
                                  for p in spec.parameters)
        transit = build_transit(dataset, spec.transit, aliased)
        independent = build_transit(dataset, spec.transit, layout)
        explicit = {**_BASE, second: _BASE[first]}
        np.testing.assert_array_equal(transit(_local(transit, explicit)),
                                      independent(_local(independent, explicit)))
