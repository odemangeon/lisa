"""Verify instrument, model and instrument-parameter identities."""

from unittest import TestCase

from lisa.posterior.core.dataset_and_instrument.instrument import Default_Instrument


class TestMethods(TestCase):
    """Exercise complete names together with the local names and ownership."""

    def test_instrument_and_default_instrument(self) -> None:
        """Preserve the short instrument name and its category-qualified identity."""
        instrument = Default_Instrument(category="LC", name="K2")
        self.assertEqual(instrument.get_name(), "K2")
        self.assertEqual(instrument.full_name, "LC_K2")

    def test_default_instrument_full_category(self) -> None:
        """A default instrument exposes its supplied category through the public API."""
        instrument = Default_Instrument(category="LC", name="K2")
        self.assertEqual(instrument.full_category, "LC")

    def test_create_model_instance_without_params(self) -> None:
        """Bind the model to its instrument and use a fully qualified identity."""
        instrument = Default_Instrument(category="LC", name="K2")
        model = instrument.create_model_instance(name="default")
        self.assertIs(model.instrument, instrument)
        self.assertEqual(model.get_name(), "default")
        self.assertEqual(model.full_name, "LC_K2_default")

    def test_create_model_instance_with_params(self) -> None:
        """Retain the model parameter's short name, qualified name and unit."""
        instrument = Default_Instrument(category="LC", name="K2", params_model={"jitter": {"unit": "wo unit"}})
        model = instrument.create_model_instance(name="default")
        self.assertIs(model.instrument, instrument)
        self.assertEqual(instrument.full_name, "LC_K2")
        self.assertEqual(model.full_name, "LC_K2_default")
        self.assertEqual(model.jitter.get_name(), "jitter")
        self.assertEqual(model.jitter.full_name, "LC_K2_default_jitter")
        self.assertEqual(model.jitter.unit, "wo unit")
