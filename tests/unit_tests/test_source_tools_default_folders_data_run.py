"""Test current run and data folder contracts with temporary roots."""

from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from lisa.posterior.core.dataset_and_instrument.dataset_database import DatasetDatabase
from lisa.tools.default_folders_data_run import RunFolder, RunFolderAttr


class RunOwner(RunFolderAttr):
    """Provide an object name for RunFolderAttr without constructing a model."""

    def get_name(self) -> str:
        """Return the fixture target name."""
        return "Target"


class TestMethods(TestCase):
    """Own a disposable root for directory lookup and prompt branches."""

    def setUp(self) -> None:
        """Create and register cleanup for the temporary root."""
        scratch = TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)

    def test_RunFolder_basics(self) -> None:
        """Resolve existing files by both relative and absolute names."""
        self.assertFalse(RunOwner().hasrun_folder)
        owner = RunOwner(run_folder=str(self.root))
        self.assertTrue(owner.hasrun_folder)
        self.assertEqual(owner.run_folder.path, str(self.root))
        file = self.root / "configuration.py"
        file.touch()
        self.assertEqual(owner.look4runfile(file.name), str(file))
        self.assertEqual(owner.look4runfile(str(file)), str(file))
        file.unlink()
        self.assertIsNone(owner.look4runfile(file.name))
        self.assertIsNone(owner.look4runfile(str(file)))

    def test_run_folder_rejects_missing_path(self) -> None:
        """Reject a missing run directory without silently creating it."""
        missing = self.root / "missing"
        with self.assertRaisesRegex(ValueError, "existing directory"):
            RunOwner(run_folder=str(missing))
        self.assertFalse(missing.exists())

    def test_run_folder_rejects_file(self) -> None:
        """An existing file cannot be used as a run directory."""
        file = self.root / "configuration.py"
        file.touch()
        with self.assertRaises(ValueError):
            RunOwner(run_folder=str(file))

    def test_run_folder_preserves_supplied_folder_object(self) -> None:
        """Consumers share the RunFolder object that carries path metadata."""
        folder = RunFolder(object_name="Target")
        owner = RunOwner(run_folder=folder)
        self.assertFalse(owner.hasrun_folder)
        folder.path = str(self.root)
        self.assertIs(owner.run_folder, folder)
        self.assertTrue(owner.hasrun_folder)

    def test_DataFolder_basics(self) -> None:
        """Resolve existing data and report unset or missing paths."""
        self.assertFalse(DatasetDatabase("Target").hasdata_folder)
        db = DatasetDatabase("Target", data_folder=str(self.root))
        file = self.root / "LC_Target_K2.txt"
        file.touch()
        self.assertTrue(db.hasdata_folder)
        self.assertEqual(db.look4datafile(file.name), str(file))
        self.assertEqual(db.look4datafile(str(file)), str(file))
        file.unlink()
        self.assertIsNone(db.look4datafile(file.name))
        self.assertIsNone(db.look4datafile(str(file)))

    def test_def_absolute_datafolder_doesnt_exist_dont_create(self) -> None:
        """Declining creation with no alternative leaves the data root unset."""
        missing = self.root / "missing"
        with (
            patch("lisa.tools.miscellaneous.QCM_utilisateur", return_value="n") as ask,
            patch("lisa.tools.miscellaneous.ask_exisiting_path", return_value=None),
        ):
            db = DatasetDatabase("Target", data_folder=str(missing))
        ask.assert_called_once()
        self.assertFalse(db.hasdata_folder)
        self.assertFalse(missing.exists())

    def test_def_absolute_datafolder_doesnt_exist_create(self) -> None:
        """Accepting creation sets the requested absolute data root."""
        missing = self.root / "missing"
        with patch("lisa.tools.miscellaneous.QCM_utilisateur", return_value="y") as ask:
            db = DatasetDatabase("Target", data_folder=str(missing))
        ask.assert_called_once()
        self.assertEqual(db.data_folder, str(missing))
        self.assertTrue(missing.is_dir())

    def test_def_default_datafolder_doesnt_exist_create(self) -> None:
        """Create the target subfolder when the current default is accepted."""
        with (
            patch("lisa.tools.default_folders_data_run.input_data_folder", str(self.root)),
            patch("lisa.tools.miscellaneous.QCM_utilisateur", return_value="y"),
        ):
            db = DatasetDatabase("Target", data_folder="default")
        self.assertTrue(db.hasdata_folder)
        self.assertTrue((self.root / "Target").is_dir())
        self.assertEqual(db.data_folder, str(self.root / "Target"))

    def test_def_default_datafolder_doesnt_exist_dont_create(self) -> None:
        """Declining a missing default leaves the root undefined."""
        with (
            patch("lisa.tools.default_folders_data_run.input_data_folder", str(self.root)),
            patch("lisa.tools.miscellaneous.QCM_utilisateur", return_value="n"),
            patch("lisa.tools.miscellaneous.ask_exisiting_path", return_value=None),
        ):
            db = DatasetDatabase("Target", data_folder="default")
        self.assertFalse(db.hasdata_folder)
        self.assertFalse((self.root / "Target").exists())
