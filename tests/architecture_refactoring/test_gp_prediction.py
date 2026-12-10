"""Exercise public GP prediction batching at the fixed R01 parameter vectors."""

from functools import partial
import json
import sys
from types import FrameType
from unittest import TestCase
from unittest.mock import patch

import numpy as np
from numpy.typing import NDArray

from lisa import Posterior

from .comparison import Tolerance
from .legacy_reference import HERE, open_reference


INPUTS = json.loads((HERE / "reference_inputs.json").read_text())["cases"]
HELIOS_RV = "RV_Sun_HELIOS_0"
GP_TARGETS = {
    "helios": ((HELIOS_RV,), ("IND-Ha_Sun_HELIOS_0",), ("IND-CaHK_Sun_HELIOS_0",)),
    "wasp-151": (("RV_WASP-151_CORALIE_0", "RV_WASP-151_SOPHIE_0"), ("LC_WASP-151_K2_0",)),
}


def predict(posterior: Posterior, grid: NDArray[np.float64], dataset: str, point: dict[str, float],
            **options: object) -> tuple[NDArray[np.float64], NDArray[np.float64] | None]:
    """Evaluate the public method with a guard against the legacy cursor loop.

    The line budget applies only to compute_model itself and aborts a
    non-progressing loop before it can build an unbounded list of chunks.
    Times are in days and outputs use the requested dataset's observable units.
    """
    names = posterior.lnposteriors.dataset_db["all"].param_model_names_list
    theta = np.array([point[name] for name in names])
    code = posterior.compute_model.__code__
    previous_trace = sys.gettrace()
    remaining = 2000

    def trace(frame: FrameType, event: str, _arg: object):
        """Limit iterations inside compute_model while allowing its real callees."""
        nonlocal remaining
        if frame.f_code is code:
            if event == "line":
                remaining -= 1
                if remaining == 0:
                    raise AssertionError("compute_model failed to finish a seven-point prediction")
            return trace
        return None

    try:
        sys.settrace(trace)
        return posterior.compute_model(grid, dataset, theta, names, **options)
    finally:
        sys.settrace(previous_trace)


class GPPredictionTest(TestCase):
    """Check prediction outputs and conditioning inputs with real GP simulators."""

    def test_batch_sizes_and_conditioning(self) -> None:
        """Vary the prediction slice while every call uses the full fitted group."""
        rtol, atol = Tolerance.MODEL.value
        for case, groups in GP_TARGETS.items():
            fixture = INPUTS[case]
            with open_reference(case, fixture) as (posterior, _, _):
                evaluate = partial(predict, posterior, point=fixture["named_vector"], key_obj="GP")
                for members in groups:
                    for target in members:
                        with self.subTest(case=case, target=target):
                            times = posterior.dataset_db[target].get_time()
                            grid = np.linspace(times.min(), times.max(), 7)
                            expected = evaluate(grid, target, split_GP_computation=None)
                            self.assertEqual(len(expected), 2)
                            self.assertTrue(all(np.isfinite(value).all() for value in expected))
                            self.assertTrue((expected[1] >= 0).all())
                            inst = posterior.model.get_instmod(target)
                            noise_model = posterior.model.get_noise_model(noise_cat=inst.noise_model_category)
                            build_predictor = noise_model._get_prefilledgpsim
                            conditioning = {
                                name: [posterior.dataset_db[name].get_datasetkwarg(field)
                                       for field in ("time", "data", "data_err")]
                                for name in members
                            }
                            batches = []

                            def record_factory(l_instmod_obj: list, l_dataset_obj: list) -> tuple:
                                """Wrap the real predictor and record its full conditioning data."""
                                dataset_names = [dataset.dataset_name for dataset in l_dataset_obj]
                                self.assertCountEqual(dataset_names, members)
                                simulator, data_kwargs, names = build_predictor(l_instmod_obj, l_dataset_obj)

                                def record_batch(*, tsim: NDArray[np.float64], l_datakwargs: list[dict],
                                                 sim_data: list, p_vect: NDArray[np.float64]) -> tuple:
                                    """Check training arrays on each call and forward to the real GP."""
                                    self.assertEqual(len(l_datakwargs), len(members))
                                    self.assertEqual(len(sim_data), len(members))
                                    for name, training, model in zip(dataset_names, l_datakwargs, sim_data):
                                        for field, values in zip(("time", "data", "data_err"), conditioning[name]):
                                            np.testing.assert_array_equal(training[field], values)
                                        self.assertEqual(np.shape(model), np.shape(training["time"]))
                                    batches.append(tsim.copy())
                                    return simulator(tsim=tsim, l_datakwargs=l_datakwargs,
                                                     sim_data=sim_data, p_vect=p_vect)

                                return record_batch, data_kwargs, names

                            for options, sizes in (
                                ({}, [7]), ({"split_GP_computation": None}, [7]),
                                ({"split_GP_computation": 1}, [1] * 7),
                                ({"split_GP_computation": np.int64(3)}, [3, 3, 1]),
                                ({"split_GP_computation": 7}, [7]), ({"split_GP_computation": 10}, [7]),
                            ):
                                with self.subTest(options=options), patch.object(
                                    noise_model, "_get_prefilledgpsim", side_effect=record_factory,
                                ) as factory:
                                    batches.clear()
                                    actual = evaluate(grid, target, **options)
                                    factory.assert_called_once()
                                    self.assertEqual([len(batch) for batch in batches], sizes)
                                    np.testing.assert_array_equal(np.concatenate(batches), grid)
                                    for observed, reference in zip(actual, expected, strict=True):
                                        self.assertEqual(observed.shape, grid.shape)
                                        np.testing.assert_allclose(observed, reference, rtol=rtol, atol=atol)

    def test_empty_invalid_and_non_gp(self) -> None:
        """Keep the empty result and leave the deterministic path independent."""
        fixture = INPUTS["helios"]
        with open_reference("helios", fixture) as (posterior, _, _):
            evaluate = partial(predict, posterior, dataset=HELIOS_RV, point=fixture["named_vector"])
            times = posterior.dataset_db[HELIOS_RV].get_time()[:7]
            for options in ({}, {"split_GP_computation": None}, {"split_GP_computation": 1}):
                with self.subTest(empty=options):
                    mean, error = evaluate(np.empty(0), key_obj="GP", **options)
                    self.assertEqual((mean.shape, error.shape), ((0,), (0,)))
            for size in (0, -1, 1.0, 1.5, True, np.bool_(False), "2", [2]):
                with self.subTest(invalid=size), self.assertRaisesRegex(ValueError, "positive integer"):
                    evaluate(times, key_obj="GP", split_GP_computation=size)
            mean, error = evaluate(times)
            explicit, explicit_error = evaluate(times, split_GP_computation=1)
            self.assertEqual(mean.shape, times.shape)
            self.assertTrue(np.isfinite(mean).all())
            np.testing.assert_array_equal(mean, explicit)
            self.assertIsNone(error)
            self.assertIsNone(explicit_error)

    def test_supersampling_and_sorted_grid(self) -> None:
        """Keep the output in original time order when sub-exposures overlap."""
        fixture = INPUTS["helios"]
        with open_reference("helios", fixture) as (posterior, _, _):
            evaluate = partial(predict, posterior, dataset=HELIOS_RV, point=fixture["named_vector"], key_obj="GP")
            start = posterior.dataset_db[HELIOS_RV].get_time()[0]
            grid = start + np.arange(7) / 1440  # One-minute spacing in days.
            options = {"supersamp": 3, "exptime": 30 / 1440}
            reference = evaluate(grid, **options, split_GP_computation=None)
            candidate = evaluate(grid, **options, split_GP_computation=5)
            rtol, atol = Tolerance.MODEL.value
            for actual, expected in zip(candidate, reference, strict=True):
                self.assertEqual(actual.shape, grid.shape)
                np.testing.assert_allclose(actual, expected, rtol=rtol, atol=atol)
            with self.assertRaisesRegex(ValueError, "not sorted"):
                evaluate(grid[::-1])
