"""Check the comparison harness independently of both scientific backends."""

from dataclasses import replace
import unittest

import numpy as np

from .comparison import Probe, Tolerance, assert_matches, capture


class ComparisonTest(unittest.TestCase):
    """Exercise projection, tolerance, structure and snapshot ownership."""

    def test_permutation_and_misbound_slots(self) -> None:
        """Correct metadata supports a local permutation; a wrong binding fails."""
        point = {"offset": 1.0, "slope": 4.0}
        inputs = (("offset", "km/s"), ("slope", "km/s/day"))
        probe = Probe(inputs, lambda v: v[0] + 3 * v[1], Tolerance.MODEL)
        reversed_probe = Probe(inputs[::-1], lambda v: probe.evaluate(v[::-1]), Tolerance.MODEL)
        reference = capture({"mean": probe}, point)
        assert_matches(reference, capture({"mean": reversed_probe}, point))
        bad = replace(reversed_probe, evaluate=probe.evaluate)
        with self.assertRaisesRegex(AssertionError, "mean"):
            assert_matches(reference, capture({"mean": bad}, point))
        wrong_unit = replace(probe, parameters=(("offset", "m/s"), inputs[1]))
        with self.assertRaisesRegex(AssertionError, "parameter metadata"):
            assert_matches(reference, capture({"mean": wrong_unit}, point))

    def test_shape_blob_nonfinite_and_policy(self) -> None:
        """Reject broadcast-compatible shapes, missing blobs and nonfinite mismatches."""
        probe = Probe((), lambda _: (np.array([np.nan, np.inf, -np.inf, 2.0]), None), Tolerance.MODEL)
        reference = capture({"blob": probe}, {})
        assert_matches(reference, capture({"blob": probe}, {}))
        for bad in (
            (np.array([[np.nan, np.inf, -np.inf, 2.0]]), None),
            (np.array([0.0, np.inf, -np.inf, 2.0]), None),
            (np.array([np.nan, -np.inf, np.inf, 2.0]), None),
            (np.array([np.nan, np.inf, -np.inf, 2.0]), np.nan),
        ):
            with self.subTest(bad=bad), self.assertRaisesRegex(AssertionError, "blob"):
                assert_matches(reference, capture({"blob": replace(probe, evaluate=lambda _: bad)}, {}))
        with self.assertRaisesRegex(AssertionError, "tolerance policy"):
            assert_matches(reference, capture({"blob": replace(probe, tolerance=Tolerance.GP_OR_SPLINE)}, {}))

    def test_owned_snapshot_and_input_mutation(self) -> None:
        """Detect state leakage even when successive calls reuse the same buffer."""
        buffer = np.zeros(1)

        def accumulate(theta: np.ndarray) -> np.ndarray:
            """Return the single-slot output buffer after accumulating theta."""
            buffer[:] += theta
            return buffer

        probe = Probe((("step", None),), accumulate, Tolerance.EXACT)
        before = capture({"mean": probe}, {"step": 1.0})
        after = capture({"mean": probe}, {"step": 1.0})
        with self.assertRaisesRegex(AssertionError, "mean"):
            assert_matches(before, after)
        np.testing.assert_equal(before["mean"].value, [1.0])

        def mutate(theta: np.ndarray) -> np.ndarray:
            """Overwrite theta to emulate an evaluator with invalid input ownership."""
            theta[0] = 9.0
            return theta

        with self.assertRaisesRegex(AssertionError, "mutated theta"):
            capture({"mean": replace(probe, evaluate=mutate)}, {"step": 1.0})

    def test_invalid_layout(self) -> None:
        """Reject repeated names and unprovided values before evaluation."""
        for names in ((("x", None), ("x", None)), (("missing", None),)):
            with self.subTest(names=names), self.assertRaisesRegex(ValueError, "layout"):
                capture({"layout": Probe(names, lambda v: v, Tolerance.EXACT)}, {"x": 1.0})
