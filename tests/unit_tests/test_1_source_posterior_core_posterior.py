"""Check the supported public Posterior configuration and dataset mapping."""

from pathlib import Path
from unittest import TestCase

from lisa import Posterior
from tests.architecture_refactoring.euler_cam import open_euler_cam


class TestMethods(TestCase):
    """Exercise construction through a supplied Python configuration."""

    def test_posterior_instance_creation_basic(self) -> None:
        """Construct an empty facade and check run settings after public setup."""
        empty = Posterior()
        self.assertIsNone(empty.config_file.path)
        with open_euler_cam(1) as (posterior, options, ingestion):
            self.assertEqual(posterior.object_name, "WASP-151")
            self.assertEqual(Path(posterior.run_folder.path), Path(options["run_folder"]))
            self.assertEqual(Path(posterior.dataset_db.data_folder), Path(options["data_folder"]))
            self.assertTrue(posterior.islocked_dataset_db)
            name = ingestion["LC_WASP-151_EulerCam.txt"]["dataset"]
            self.assertEqual(posterior.dataset_db[name].dataset_name, "LC_WASP-151_EulerCam_0")
            self.assertEqual(posterior.model.get_instmod_fullname(dataset_name=name), "LC_EulerCam_inst0")
