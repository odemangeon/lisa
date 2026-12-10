"""Exercise portable light-curve ingestion, validation and storage contracts."""

from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import numpy as np

from lisa.posterior.core.dataset_and_instrument.manager_dataset_instrument import Manager_Inst_Dataset
from lisa.posterior.exoplanet.dataset_and_instrument.lc import K2, LC_Dataset


class TestMethods(TestCase):
    """Own a two-row normalized-flux table with time in days per case."""

    def setUp(self) -> None:
        """Create a portable file and a publicly routed LC dataset."""
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.file = Path(directory.name) / "LC_K2-19_K2.txt"
        self.file.write_text("time flux flux_err\n1 1.0 .001\n2 .99 .002\n")
        self.dataset = Manager_Inst_Dataset().create_dataset(str(self.file))

    def test_manage_default_instrument_instance(self) -> None:
        """Resolve the default visit identity and expose native numerical columns."""
        self.assertIsInstance(self.dataset, LC_Dataset)
        self.assertEqual(Path(self.dataset.filepath), self.file)
        self.assertEqual(self.dataset.filename, self.file.name)
        self.assertEqual(self.dataset.object_name, "K2-19")
        self.assertIs(self.dataset.instrument, K2)
        self.assertEqual(self.dataset.dataset_name, "LC_K2-19_K2_0")
        self.assertFalse(self.dataset.is_dataset_content_stored)
        np.testing.assert_array_equal(self.dataset.get_time(), [1.0, 2.0])
        np.testing.assert_array_equal(self.dataset.get_data(), [1.0, 0.99])
        np.testing.assert_array_equal(self.dataset.get_data_err(), [0.001, 0.002])
        self.assertEqual(self.dataset.get_nb_data_points(), 2)

    def test_missing_uncertainty_column(self) -> None:
        """Reject a light curve whose table omits the required error column."""
        self.file.write_text("time flux\n1 1.0\n")
        with self.assertRaisesRegex(ValueError, "flux_err"):
            self.dataset.load_dataset_content()

    def test_store_loaded_table(self) -> None:
        """An explicit store request keeps the table available without rereading."""
        expected = self.dataset.load_dataset_content()
        self.dataset.load_dataset_content(store=True)
        self.assertTrue(self.dataset.is_dataset_content_stored)
        self.file.unlink()
        self.assertTrue(self.dataset.get_dataset_content().equals(expected))
