"""Check filename transformations and the current dataset parser entry point."""

from unittest import TestCase

from lisa.posterior.core.dataset_and_instrument.dataset import Core_Dataset
from lisa.tools.miscellaneous import get_filename_from_file_path, get_filename_woext_from_filename, spacestring_like


class TestMethods(TestCase):
    """Exercise pure path and filename checks without reading the filesystem."""

    def test_spacestring_like(self) -> None:
        """Return as many spaces as the input has characters."""
        self.assertEqual(spacestring_like("test"), "    ")

    def test_get_filename_from_filepath(self) -> None:
        """Strip parent directories from a representative data path."""
        self.assertEqual(get_filename_from_file_path("/observations/K2-19/example.rdb"), "example.rdb")

    def test_get_filename_woext_from_filename(self) -> None:
        """Remove the extension while preserving the name."""
        self.assertEqual(get_filename_woext_from_filename("example.rdb"), "example")

    def test_interpret_data_filename(self) -> None:
        """Parse category, instrument, target and explicit or implicit visit."""
        for filename, expected in (
            ("LC_K2-19_K2.txt", ("LC", "K2", "K2-19", 0)),
            ("RV_K2-3_HARPS_2.txt", ("RV", "HARPS", "K2-3", 2)),
        ):
            info = Core_Dataset.interpret_data_filename(filename)
            self.assertEqual(tuple(info[key] for key in ("inst_cat", "inst_name", "object", "number")), expected)
