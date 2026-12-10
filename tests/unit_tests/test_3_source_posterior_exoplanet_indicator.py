"""Exercise the standard FWHM dataset and instrument routing contracts."""

from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import numpy as np

from lisa.posterior.core.dataset_and_instrument.dataset_database import DatasetDatabase
from lisa.posterior.core.dataset_and_instrument.indicator import ESPRESSO_FWHM, IND_Dataset
from lisa.posterior.core.dataset_and_instrument.manager_dataset_instrument import Manager_Inst_Dataset


class TestMethods(TestCase):
    """Check identity and columns used to distinguish indicators from RV data."""

    def test_default_properties(self) -> None:
        """Route a numbered indicator visit to its category, not the RV class."""
        with TemporaryDirectory() as directory:
            path = Path(directory) / "IND-FWHM_TOI-175_ESPRESSO_1.txt"
            path.write_text("time FWHM FWHM_err\n1 4.0 0.1\n2 4.2 0.2\n")
            manager = Manager_Inst_Dataset()
            dataset = manager.create_dataset(str(path))
            self.assertIsInstance(dataset, IND_Dataset)
            self.assertIs(dataset.instrument, ESPRESSO_FWHM)
            self.assertEqual(dataset.indicator_category, "FWHM")
            self.assertEqual(dataset.instrument.full_category, "IND-FWHM")
            self.assertEqual(dataset.dataset_name, path.stem)
            db = DatasetDatabase(object_name="TOI-175", data_folder=directory)
            db._add_a_dataset(dataset)
            self.assertIs(db[path.stem], dataset)
            np.testing.assert_array_equal(dataset.get_data(), [4.0, 4.2])
            np.testing.assert_array_equal(dataset.get_data_err(), [0.1, 0.2])
