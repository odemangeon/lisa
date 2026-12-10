"""Test registration in a private instrument and dataset registry per case."""

from unittest import TestCase
from unittest.mock import patch

from lisa.posterior.core.dataset_and_instrument.manager_dataset_instrument import Manager_Inst_Dataset
from lisa.posterior.exoplanet.dataset_and_instrument.lc import LC_Dataset, LC_Instrument


class TestMethods(TestCase):
    """Own a temporary singleton and restore the original object after each test."""

    def setUp(self) -> None:
        """Isolate all registry writes, including those from failed assertions."""
        registry = patch.object(Manager_Inst_Dataset, "instance", None)
        registry.start()
        self.addCleanup(registry.stop)
        self.manager = Manager_Inst_Dataset()

    def test_manage_dataset_associated_to_inst_category_database(self) -> None:
        """Register a real LC dataset class and check accepted category keys."""
        self.assertEqual(self.manager.get_available_inst_cat(), [])
        self.manager.add_available_inst_cat(LC_Instrument, LC_Dataset)
        self.assertEqual(self.manager.get_available_inst_cat(), ["LC"])
        self.assertIs(self.manager.get_dataset_subclass(inst_cat="LC"), LC_Dataset)
        self.assertTrue(self.manager.validate_inst_cat("LC"))
        self.assertFalse(self.manager.validate_inst_cat("Truc"))

    def test_manage_instrument_instance_associated_to_inst_name_database(self) -> None:
        """Register an explicit instrument and retrieve the same instance."""
        self.assertFalse(self.manager.get_available_inst_name())
        self.manager.add_available_inst_cat(LC_Instrument, LC_Dataset)
        instrument = LC_Instrument(name="K2")
        self.manager.add_available_inst(instrument)
        self.assertEqual(self.manager.get_available_inst_name(), {"LC": ["K2"]})
        self.assertIs(self.manager.get_inst(inst_name="K2", inst_cat="LC"), instrument)
        self.assertTrue(self.manager.is_available_inst(inst_name="K2", inst_cat="LC"))
        self.assertFalse(self.manager.is_available_inst(inst_name="Truc", inst_cat="LC"))

    def test_list_registered_category_before_adding_instruments(self) -> None:
        """A registered category can be queried even while it has no instruments."""
        self.manager.add_available_inst_cat(LC_Instrument, LC_Dataset)
        self.assertFalse(self.manager.get_available_inst_name(inst_cat="LC"))

    def test_manage_default_instrument_instance(self) -> None:
        """Construct a default instrument using the registered category class."""
        self.manager.add_available_inst_cat(LC_Instrument, LC_Dataset)
        self.manager.add_available_def_inst("LC", "K2")
        self.assertEqual(self.manager.get_available_inst_name(), {"LC": ["K2"]})
        self.assertIsInstance(self.manager.get_inst(inst_name="K2", inst_cat="LC"), LC_Instrument)
