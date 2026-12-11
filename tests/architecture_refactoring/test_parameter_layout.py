"""Qualify deterministic projections and the independent-nuisance reference."""

from collections.abc import Mapping
from dataclasses import replace
from math import fsum
from pathlib import Path
import pickle
import unittest

import numpy as np
from numpy.typing import NDArray

from lisa.posterior.core.parameter_layout import ParameterLayout, ParameterProjection, bind_visits
from lisa.posterior.core.resolve_run import resolve_run
from lisa.posterior.core.run_spec import ParameterSpec, PriorSpec, RunSpec

from .comparison import assert_matches, capture
from .euler_cam import FREE_NAMES, INSTRUMENTS, nominal_points, open_euler_cam
from .euler_cam_independent import JITTERS, OFFSETS, independent_points, open_euler_cam_independent
from .legacy_probes import legacy_probes
from .test_euler_cam import gaussian_log_density


_PRIOR = PriorSpec("uniform", (("vmin", 0.0), ("vmax", 1.0)))
_PHYSICAL_UNITS = {
    "P": "day", "tic": "day", "rho": "solar density",
    "DeltaF": "normalized flux", "jitter": "normalized flux",
}


def _point_vector(layout: ParameterLayout, point: Mapping[str, float]) -> NDArray[np.float64]:
    """Pack named physical values into the layout's global float64 order.

    Parameters
    ----------
    layout : ParameterLayout
        Global free-parameter metadata.
    point : mapping of str to float
        Sampled values by canonical name in the layout's physical units.

    Returns
    -------
    ndarray, shape (len(layout.names),)
        Input in global slot order.
    """
    return np.array([point[name] for name in layout.names], dtype=np.float64)


def _values(projection: ParameterProjection, theta: NDArray[np.float64]) -> dict[str, float]:
    """Read physical values by their local identities for test comparisons.

    Parameters
    ----------
    projection : ParameterProjection
        A visit or dependency binding.
    theta : ndarray, shape (projection.global_size,)
        Global free values in layout order.

    Returns
    -------
    dict of str to float
        Bound values, including aliases and fixed inputs, in metadata units.
    """
    values = projection.physical_values(projection.project(theta))
    return dict(zip((record.name for record in projection.requirements), values, strict=True))


class ParameterLayoutTests(unittest.TestCase):
    """Test binding behavior directly and through all approved light curves."""

    def test_visit_layouts_match_named_legacy_inputs(self) -> None:
        """Check 11/11/13 coordinates, 11 local inputs and named units against legacy."""
        points = nominal_points()
        cases = (
            (open_euler_cam(1), points["eccentric"], 11),
            (open_euler_cam(2), points["eccentric"], 11),
            (open_euler_cam_independent(), independent_points()["eccentric"], 13),
        )
        for context, point, dimension in cases:
            with self.subTest(dimension=dimension), context as (legacy, _, _):
                spec = resolve_run(legacy.config_file.path)
                exact_spec = pickle.dumps(spec)
                other = resolve_run(legacy.config_file.path)
                layout = ParameterLayout(spec.parameters)
                independent = ParameterLayout(reversed(other.parameters))
                projections = bind_visits(spec, layout)
                rebuilt = bind_visits(other, independent)
                self.assertEqual(len(layout.names), dimension)
                self.assertEqual(layout.names, tuple(sorted(point)))
                self.assertEqual(layout.free_parameters, independent.free_parameters)
                legacy_global = legacy.lnposteriors.dataset_db["all"].param_model_names_list
                self.assertCountEqual(layout.names, legacy_global)
                self.assertNotEqual(layout.names, tuple(legacy_global))
                theta = _point_vector(layout, point)
                original = theta.copy()
                legacy_params = {
                    p.get_name(include_prefix=True, recursive=True, force_no_duplicate=True): p
                    for p in legacy.model.get_list_params(main=True, recursive=True, no_duplicate=False)
                }
                for dataset, projection, repeat in zip(spec.datasets, projections, rebuilt, strict=True):
                    with self.subTest(visit=dataset.visit):
                        local_names = tuple(p.name for p in projection.free_parameters)
                        self.assertEqual(len(local_names), 11)
                        legacy_entry = legacy.lnlikelihoods.dataset_db[dataset.name]
                        legacy_names = legacy_entry.param_model_names_list
                        legacy_ordered = np.array([point[name] for name in legacy_names])
                        self.assertEqual(dict(zip(local_names, projection.project(theta), strict=True)),
                                         dict(zip(legacy_names, legacy_ordered, strict=True)))
                        self.assertEqual(projection.requirements, repeat.requirements)
                        self.assertEqual(projection.free_parameters, repeat.free_parameters)
                        np.testing.assert_array_equal(projection.project(theta), repeat.project(theta))

                        physical = _values(projection, theta)
                        self.assertEqual(len(physical), 12)
                        for record in projection.requirements:
                            parameter = legacy_params[record.name]
                            target = parameter if parameter.duplicate is None else parameter.duplicate
                            self.assertEqual(record.canonical_name, target.full_name)
                            expected_unit = _PHYSICAL_UNITS.get(record.name.rsplit("_", 1)[1], "dimensionless")
                            self.assertEqual(record.unit, expected_unit)
                            self.assertEqual(physical[record.name], point[target.full_name] if target.free else target.value)

                        reverse = layout.bind(tuple(reversed(physical)))
                        local = reverse.project(theta)
                        self.assertEqual(tuple(p.name for p in reverse.free_parameters), tuple(reversed(local_names)))
                        np.testing.assert_array_equal(reverse.physical_values(local), list(reversed(physical.values())))
                        local[:] = -999.0
                        np.testing.assert_array_equal(repeat.project(theta), projection.project(theta))
                np.testing.assert_array_equal(theta, original)
                self.assertEqual(pickle.dumps(spec), exact_spec)

    def test_paired_visits_preserve_configuration_order(self) -> None:
        """Bind reversed configured visits by dataset identity rather than row count or index."""
        with open_euler_cam(2) as (legacy, _, _):
            spec = resolve_run(legacy.config_file.path)
            with Path(legacy.config_file.path).open("a") as source:
                source.write("\nl_dataset = l_dataset[::-1]\n")
            reversed_spec = resolve_run(legacy.config_file.path)
        self.assertEqual(reversed_spec.datasets, spec.datasets[::-1])
        self.assertEqual(reversed_spec.transits, spec.transits[::-1])
        self.assertEqual(reversed_spec.gaussians, spec.gaussians[::-1])
        self.assertEqual(reversed_spec.parameters, spec.parameters)
        layout = ParameterLayout(spec.parameters)
        forward = bind_visits(spec, layout)
        reverse = bind_visits(reversed_spec, layout)
        self.assertEqual(tuple(p.requirements for p in reverse), tuple(p.requirements for p in forward[::-1]))

    def test_independent_fixture_science_and_perturbations(self) -> None:
        """Qualify normalized legacy densities and isolate each nuisance numerically."""
        with (open_euler_cam(2) as (shared, shared_options, shared_ingestion),
              open_euler_cam_independent() as (independent, options, ingestion)):
            spec = resolve_run(independent.config_file.path)
            layout = ParameterLayout(spec.parameters)
            bindings = bind_visits(spec, layout)
            probes = legacy_probes(independent)
            shared_probes = legacy_probes(shared)
            self.assertEqual(ingestion, shared_ingestion)
            self.assertEqual(options["duplicates"], {})
            for section in ("orbital_model", "transit_model", "LDs", "SuperSamps_LC", "frozen_values"):
                self.assertEqual(options[section], shared_options[section])
            for category in ("stars", "planets", "LDs"):
                self.assertEqual(options["individual_priors"][category], shared_options["individual_priors"][category])
            priors = options["individual_priors"]["instruments"]["LC"]["EulerCam"]
            self.assertEqual(priors["inst0"], shared_options["individual_priors"]["instruments"]["LC"]["EulerCam"]["inst0"])
            self.assertEqual(priors["inst1"], priors["inst0"])
            self.assertIsNot(priors["inst1"], priors["inst0"])

            points = independent_points()
            for orbit, point in points.items():
                with self.subTest(orbit=orbit):
                    baseline = capture(probes, point)
                    self._check_densities(spec, bindings, layout, point, baseline)
                    shared_point = nominal_points()[orbit]
                    equal_point = dict(shared_point, **{OFFSETS[1]: shared_point[OFFSETS[0]],
                                                        JITTERS[1]: shared_point[JITTERS[0]]})
                    shared_snapshot = capture(shared_probes, shared_point)
                    same_nuisance = capture(probes, equal_point)
                    for label in ("observed", "likelihood/all"):
                        # Compare the physical output at the same parameter
                        # values even though C has two extra free coordinates.
                        expected = shared_snapshot[label]
                        candidate = replace(same_nuisance[label], parameters=expected.parameters)
                        assert_matches({label: expected}, {label: candidate})

            point = points["eccentric"]
            original = capture(probes, point)
            shared_change = dict(point, b_Rrat=point["b_Rrat"] + 0.007)
            changed = capture(probes, shared_change)
            initial_theta = _point_vector(layout, point)
            changed_theta = _point_vector(layout, shared_change)
            for dataset, binding in zip(spec.datasets, bindings, strict=True):
                before, after = _values(binding, initial_theta), _values(binding, changed_theta)
                self.assertEqual({name for name in before if before[name] != after[name]}, {"b_Rrat"})
                delta = original["observed"].value[dataset.name]["mean"] - changed["observed"].value[dataset.name]["mean"]
                self.assertGreater(float(np.max(np.abs(delta))), 1e-5)

            for visit, (offset, jitter) in enumerate(zip(OFFSETS, JITTERS, strict=True)):
                for parameter, shift in ((offset, 0.005), (jitter, 0.002)):
                    with self.subTest(parameter=parameter):
                        shifted_point = dict(point, **{parameter: point[parameter] + shift})
                        shifted_theta = _point_vector(layout, shifted_point)
                        shifted = capture(probes, shifted_point)
                        self._check_densities(spec, bindings, layout, shifted_point, shifted)
                        for index, (dataset, binding) in enumerate(zip(spec.datasets, bindings, strict=True)):
                            values = _values(binding, initial_theta)
                            perturbed = _values(binding, shifted_theta)
                            self.assertEqual({name for name in values if values[name] != perturbed[name]},
                                             {parameter} if index == visit else set())
                            before = original["observed"].value[dataset.name]["mean"]
                            after = shifted["observed"].value[dataset.name]["mean"]
                            label = f"likelihood/{dataset.name}"
                            if index == visit and parameter == offset:
                                np.testing.assert_allclose(after, before + shift, atol=1e-12, rtol=1e-11)
                            else:
                                np.testing.assert_array_equal(after, before)
                            if index == visit:
                                self.assertNotEqual(original[label].value, shifted[label].value)
                            else:
                                assert_matches({label: original[label]}, {label: shifted[label]})
            assert_matches(original, capture(probes, point))

    def _check_densities(self, spec: RunSpec, bindings: tuple[ParameterProjection, ...],
                         layout: ParameterLayout, point: Mapping[str, float], snapshot: dict) -> None:
        """Compare every legacy Gaussian group and total to the normalized oracle.

        Parameters
        ----------
        spec : RunSpec
            Resolved observations and Gaussian membership.
        bindings : tuple of ParameterProjection
            Parameter dependencies in dataset order.
        layout : ParameterLayout
            Layout matching the bindings.
        point : mapping of str to float
            Named physical values, including additive jitter in flux units.
        snapshot : dict
            Legacy mean predictions, natural-log densities and membership.

        Raises
        ------
        AssertionError
            If the grouping, sum of prior terms, or normalized Gaussian
            density disagrees with the captured reference.
        """
        theta = _point_vector(layout, point)
        direct = []
        groups = {}
        for dataset, binding, gaussian in zip(spec.datasets, bindings, spec.gaussians, strict=True):
            table = {column.name: column.values for column in dataset.columns}
            values = _values(binding, theta)
            mean = snapshot["observed"].value[dataset.name]["mean"]
            density = gaussian_log_density(table[dataset.flux_column], mean, table[dataset.uncertainty_column],
                                           values[gaussian.jitter_parameter])
            direct.append(density)
            group = f"gaussian/{dataset.instrument_model}"
            groups[group] = (dataset.name,)
            for label in (f"likelihood/{dataset.name}", f"group/{group}"):
                observation = snapshot[label]
                assert_matches({label: replace(observation, value=density)}, {label: observation})
        self.assertEqual(snapshot["likelihood_groups"].value, groups)
        likelihood = fsum(direct)
        priors = [value.value for label, value in snapshot.items() if label.startswith("prior_term/")]
        self.assertEqual(len(priors), 13)
        prior = fsum(priors)
        for label, value in (("likelihood/all", likelihood), ("prior/all", prior),
                             ("posterior/all", (likelihood + prior, likelihood, prior))):
            observation = snapshot[label]
            assert_matches({label: replace(observation, value=value)}, {label: observation})

    def test_all_fixed_configuration(self) -> None:
        """Resolve an all-fixed transit and produce zero free and complete physical inputs."""
        point = nominal_points()["eccentric"]
        values = {name: {"value": value, "unit": None} for name, value in point.items()}
        with open_euler_cam(1) as (legacy, _, _):
            path = Path(legacy.config_file.path)
            with path.open("a") as source:
                source.write(f"\nfrozens += {list(point)!r}\nfrozen_values.update({values!r})\n")
            spec = resolve_run(path)
        layout = ParameterLayout(spec.parameters)
        projection, = bind_visits(spec, layout)
        self.assertEqual(layout.names, ())
        self.assertEqual(projection.free_parameters, ())
        theta = np.empty(0, dtype=np.float64)
        self.assertEqual(_values(projection, theta), dict(point, LC_EulerCam_inst0_contam=0.0))

    def test_derived_dependencies_and_fixed_aliases(self) -> None:
        """Reuse fixed results and expand mixed dependencies in declared physical order."""
        free = ParameterSpec("p", "p", "free input", "dimensionless", prior=_PRIOR)
        fixed = ParameterSpec("c", "c", "constant input", "dimensionless", fixed_value=3)
        alias = ParameterSpec("c_view", "c", "constant alias", "dimensionless")
        free_alias = ParameterSpec("p_view", "p", "free alias", "dimensionless")
        layout = ParameterLayout((alias, free_alias, fixed, free))
        theta = np.array([0.75])
        calls = []

        def transform(values: NDArray[np.float64]) -> float:
            """Record explicit ordered inputs and return a scalar test reduction."""
            calls.append(tuple(values))
            return float(np.sum(values))

        fixed_dependencies = layout.bind(("c_view", "c"))
        constant = fixed_dependencies.bind_transform(transform)
        empty = fixed_dependencies.project(theta)
        self.assertEqual(calls, [(3.0, 3.0)])
        self.assertEqual((constant(empty), constant(empty)), (6.0, 6.0))
        self.assertEqual(calls, [(3.0, 3.0)])

        mixed = layout.bind(("p_view", "c_view", "p"))
        derived = mixed.bind_transform(transform)
        self.assertEqual(derived.projection.free_parameters, (free,))
        self.assertEqual(calls, [(3.0, 3.0)])
        self.assertEqual(derived(mixed.project(theta)), 4.5)
        self.assertEqual(derived(mixed.project(np.array([0.5]))), 4.0)
        self.assertEqual(calls[-2:], [(0.75, 3.0, 0.75), (0.5, 3.0, 0.5)])
        result = mixed.physical_values(mixed.project(theta))
        result[:] = -10
        np.testing.assert_array_equal(mixed.physical_values(mixed.project(theta)), [0.75, 3.0, 0.75])

    def test_invalid_definitions_requirements_and_vectors(self) -> None:
        """Diagnose duplicate, unresolved, conflicting and malformed numeric bindings."""
        free = ParameterSpec("f", "f", "free", "dimensionless", prior=_PRIOR)
        alias = ParameterSpec("alias", "f", "alias", "dimensionless")
        cases = (
            ((free, free), "duplicate parameter identity"),
            ((alias,), "unknown canonical parameter"),
            ((alias, replace(free, canonical_name=alias.name)), "instead of a canonical parameter"),
            ((free, replace(alias, unit="day")), "conflicts"),
            ((free, replace(alias, fixed_value=1)), "conflicts"),
            ((free, replace(alias, prior=_PRIOR)), "conflicts"),
            ((replace(free, fixed_value=1),), "exclusively"),
            ((replace(free, prior=None),), "finite fixed value"),
            ((replace(free, prior=None, fixed_value=float("nan")),), "finite fixed value"),
        )
        for definitions, message in cases:
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                ParameterLayout(definitions)
        layout = ParameterLayout((alias, free))
        with self.assertRaisesRegex(ValueError, "repeated identities"):
            layout.bind(("f", "f"))
        with self.assertRaisesRegex(ValueError, "Unknown local parameter requirements"):
            layout.bind(("absent",))
        projection = layout.bind(("alias",))
        with self.assertRaisesRegex(ValueError, "Global theta.*shape"):
            projection.project(np.zeros((1, 1)))
        with self.assertRaisesRegex(ValueError, "Global theta.*float64"):
            projection.project(np.ones(1, dtype=np.float32))
        with self.assertRaisesRegex(ValueError, "Local theta.*shape"):
            projection.physical_values(np.ones(2))

    def test_invalid_visit_associations(self) -> None:
        """Reject a layout from a different spec and inconsistent component membership."""
        with open_euler_cam(1) as (legacy, _, _):
            spec = resolve_run(legacy.config_file.path)
        layout = ParameterLayout(spec.parameters)
        with self.assertRaisesRegex(ValueError, "does not match"):
            bind_visits(spec, ParameterLayout(spec.parameters[:-1]))
        with self.assertRaisesRegex(ValueError, "does not match"):
            bind_visits(replace(spec, parameters=(*spec.parameters, spec.parameters[0])), layout)
        with self.assertRaisesRegex(ValueError, "membership"):
            bind_visits(replace(spec, gaussians=()), layout)
        with self.assertRaisesRegex(ValueError, "instrument model"):
            bind_visits(replace(spec, gaussians=(replace(spec.gaussian, instrument_model=INSTRUMENTS[1]),)), layout)
