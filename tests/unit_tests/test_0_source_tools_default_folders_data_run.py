"""Check the run-folder identity contract shared by model configuration."""

from tempfile import TemporaryDirectory
from unittest import TestCase

from lisa.tools.default_folders_data_run import RunFolder


class TestMethods(TestCase):
    """Check target identity independently of the configurable location."""

    def test_posterior_instance_creation_basic(self) -> None:
        """Associate a target with a valid directory while keeping its name read-only."""
        folder = RunFolder(object_name="testobject")
        self.assertEqual(folder.object_name, "testobject")
        self.assertIsNone(folder.path)
        with TemporaryDirectory() as directory:
            folder.path = directory
            self.assertEqual(folder.path, directory)
        with self.assertRaises(AttributeError):
            folder.object_name = "other"
