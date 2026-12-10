"""Exercise the comparison harness against the two qualified legacy analyses."""

from dataclasses import replace
import json
from math import fsum, log, pi
import unittest

import numpy as np
from numpy.typing import NDArray

from .comparison import Observation, Probe, assert_matches, capture
from .legacy_probes import documented_probe, legacy_probes
from .legacy_reference import HERE, open_reference
from .reader_compatibility import CORRECTED_REFERENCE


INPUTS = json.loads((HERE / "reference_inputs.json").read_text())["cases"]
QUALIFIED = json.loads(CORRECTED_REFERENCE.read_text())["cases"]


def reversed_probe(probe: Probe) -> Probe:
    """Expose the same evaluator with reversed free-coordinate metadata."""
    def evaluate(theta: NDArray[np.float64]) -> object:
        """Restore the evaluator's local ordering on its one-dimensional input."""
        return probe.evaluate(theta[::-1].copy())

    return replace(probe, parameters=probe.parameters[::-1], evaluate=evaluate)


class LegacyComparisonTest(unittest.TestCase):
    """Compare separately built legacy callables at identical physical points."""

    def test_scientific_views_and_repeated_evaluation(self) -> None:
        """Compare full and component predictions, groups, densities and blobs.

        Exercise alternating valid points, an independent evaluator using
        reversed input metadata, and prior rejection followed by recovery.
        """
        for case, fixture in INPUTS.items():
            with (
                self.subTest(case=case),
                open_reference(case, fixture) as (reference, _, _),
                open_reference(case, fixture) as (candidate, _, _),
            ):
                old = legacy_probes(reference)
                new = {name: reversed_probe(probe) for name, probe in legacy_probes(candidate).items()}
                a = fixture["named_vector"]
                b = dict(a, RV_A=a["RV_A"] * 0.9)
                if case == "wasp-151":
                    b["b_Rrat"] *= 1.01  # Also vary the cached transit parameters.
                invalid = dict(a, **({"RV_tau": -1.0} if case == "helios" else {"b_Rrat": -1.0}))

                first = capture(old, a)
                second = capture(old, b)
                changed = capture(new, b)
                reconstructed = capture(new, a)
                assert_matches(first, reconstructed)
                assert_matches(second, changed)
                assert_matches(first, capture(old, a))
                assert_matches(second, capture(new, b))
                self.assertNotEqual(first["likelihood/all"].value, second["likelihood/all"].value)
                for label in ("prior/all", "likelihood/all", "posterior/all"):
                    before, after = first[label], second[label]
                    other_before, other_after = reconstructed[label], changed[label]
                    if label == "posterior/all":
                        delta = after.value[0] - before.value[0]
                        other_delta = other_after.value[0] - other_before.value[0]
                    else:
                        delta = after.value - before.value
                        other_delta = other_after.value - other_before.value
                    assert_matches(
                        {label: replace(before, value=delta)},
                        {label: replace(other_before, value=other_delta)},
                    )

                selected = ("prior/all", "posterior/all")
                rejected = capture({label: old[label] for label in selected}, invalid)
                assert_matches(rejected, capture({label: new[label] for label in selected}, invalid))
                self.assertEqual(rejected["prior/all"].value, -np.inf)
                self.assertEqual(rejected["posterior/all"].value, (-np.inf, None, None))
                if case == "wasp-151":
                    label = "prediction/LC_WASP-151_K2_0/b_tr"
                    near_star = dict(a, A_rho=1e-10)
                    blocked = capture({label: old[label]}, near_star)
                    assert_matches(blocked, capture({label: new[label]}, near_star))
                    np.testing.assert_array_equal(blocked[label].value[0], np.full(7, -np.inf))
                assert_matches(first, capture(new, a))

                qualified = QUALIFIED[case]
                names_with_units = tuple((p["name"], p["unit"]) for p in qualified["ordered_parameters"])
                for dataset in qualified["public_ingestion"].values():
                    view = first["observed"].value[dataset["dataset"]]
                    for values in view.values():
                        self.assertEqual(values.shape, (dataset["rows"],))
                        self.assertTrue(np.all(np.isfinite(values)))
                totals = qualified["results"]
                for label in ("prior", "likelihood"):
                    observation = first[f"{label}/all"]
                    assert_matches({label: replace(observation, value=totals[label])}, {label: observation})
                for snapshot in (first, second, reconstructed, changed):
                    prior = snapshot["prior/all"]
                    blob_prior = snapshot["posterior/all"].value[2]
                    assert_matches({"blob prior": prior}, {"blob prior": replace(prior, value=blob_prior)})
                assert_matches({"posterior/all": Observation(
                    names_with_units, first["posterior/all"].tolerance,
                    (totals["posterior"], totals["likelihood"], totals["prior"]),
                )}, {"posterior/all": first["posterior/all"]})
                for dataset, value in qualified["dataset_log_likelihoods"].items():
                    label = f"likelihood/{dataset}"
                    assert_matches({label: replace(first[label], value=value)}, {label: first[label]})

                expected_groups = (
                    {"RV": ("RV_Sun_HELIOS_0",), "CaHK": ("IND-CaHK_Sun_HELIOS_0",),
                     "Ha": ("IND-Ha_Sun_HELIOS_0",)}
                    if case == "helios" else
                    {"RV": ("RV_WASP-151_CORALIE_0", "RV_WASP-151_SOPHIE_0"),
                     "LC": ("LC_WASP-151_K2_0",)}
                )
                actual_groups = first["likelihood_groups"].value
                self.assertEqual(
                    {name.split("/")[1]: members for name, members in actual_groups.items()
                     if name.startswith("GP1D/")},
                    expected_groups,
                )
                prior_terms = (item.value for label, item in first.items()
                               if label.startswith(("prior_term/", "joint_prior_term/")))
                assert_matches(
                    {"prior": first["prior/all"]},
                    {"prior": replace(first["prior/all"], value=fsum(prior_terms))},
                )
                group_values = (item.value for label, item in first.items() if label.startswith("group/"))
                assert_matches(
                    {"all": first["likelihood/all"]},
                    {"all": replace(first["likelihood/all"], value=fsum(group_values))},
                )

                # The public builder also exposes the scalar callback signature.
                candidate.create_lnposteriors(with_blobs=False)
                scalar_entry = candidate.lnposteriors.dataset_db["all"]
                scalar = documented_probe(
                    scalar_entry, dict(names_with_units), first["posterior/all"].tolerance,
                )
                for point, expected in ((a, totals["posterior"]), (invalid, -np.inf)):
                    assert_matches(
                        {"scalar": replace(first["posterior/all"], value=expected)},
                        capture({"scalar": scalar}, point),
                    )

    def test_deliberate_legacy_likelihood_changes(self) -> None:
        """Detect changed Gaussian normalization and split WASP-151 RV covariance."""
        fixture = INPUTS["wasp-151"]
        with open_reference("wasp-151", fixture) as (posterior, _, _):
            probes = legacy_probes(posterior)
            a = fixture["named_vector"]
            rv_label = "group/GP1D/RV"
            gp = probes[rv_label]
            gaussian_label = "likelihood/LC_WASP-151_EulerCam_0"
            gaussian = probes[gaussian_label]
            membership = capture({"groups": probes["likelihood_groups"]}, a)["groups"].value
            rv_members = membership["GP1D/RV"]
            individual = [probes[f"likelihood/{name}"] for name in rv_members]
            group_names = [name for name, _ in gp.parameters]
            projections = [[group_names.index(name) for name, _ in p.parameters] for p in individual]
            gaussian_rows = len(posterior.dataset_db["LC_WASP-151_EulerCam_0"].get_time())

            def drop_gaussian_constant(theta: NDArray[np.float64]) -> float:
                """Omit the additive -N/2 log(2π) from the normalized Gaussian."""
                return gaussian.evaluate(theta) + 0.5 * gaussian_rows * log(2 * pi)

            def split_rv_group(theta: NDArray[np.float64]) -> float:
                """Evaluate independent marginals, dropping off-diagonal covariance."""
                return fsum(probe.evaluate(theta[idx]) for probe, idx in zip(individual, projections, strict=True))

            reference = capture({rv_label: gp, gaussian_label: gaussian}, a)
            for label, broken in (
                (gaussian_label, replace(gaussian, evaluate=drop_gaussian_constant)),
                (rv_label, replace(gp, evaluate=split_rv_group)),
            ):
                with self.subTest(label=label), self.assertRaisesRegex(AssertionError, label):
                    assert_matches(
                        {label: reference[label]},
                        capture({label: broken}, a),
                    )
