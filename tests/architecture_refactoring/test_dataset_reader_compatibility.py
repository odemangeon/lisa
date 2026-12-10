"""Exercise whitespace and explicit separators through the public LC reader."""

from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import pandas as pd
from pandas.testing import assert_frame_equal

from lisa.posterior.core.dataset_and_instrument.manager_dataset_instrument import Manager_Inst_Dataset
from lisa.posterior.exoplanet.dataset_and_instrument.lc import LC_Dataset


class DatasetReaderCompatibilityTest(TestCase):
    """Use small K2 datasets with times in days and normalized fluxes."""

    def dataset(self, content: str) -> LC_Dataset:
        """Write a temporary file and route it through the public dataset factory."""
        scratch = TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        path = Path(scratch.name) / "LC_K2-19_K2.txt"
        path.write_text(content)
        return Manager_Inst_Dataset().create_dataset(str(path))

    def test_whitespace_comments_header_and_explicit_flags(self) -> None:
        """Preserve row order, auxiliary columns and supplied instrument flags."""
        dataset = self.dataset(
            "skip this preamble\n! ignored comment\n\n"
            "time\tflux  flux_err\tbackground  inst_flag\n"
            "2.5   .99\t.002  15.5  4 ! trailing comment\n"
            "1.5\t1.0 .001\t12.5\t2\n"
        )
        expected = pd.DataFrame({
            "time": [2.5, 1.5], "flux": [0.99, 1.0], "flux_err": [0.002, 0.001],
            "background": [15.5, 12.5], "inst_flag": [4, 2],
        })
        assert_frame_equal(dataset.load_dataset_content(skip_rows=1, comment="!"), expected)

    def test_non_whitespace_mode_and_default_flags(self) -> None:
        """Keep the tab default and allow an explicit delimiter in this mode."""
        expected = pd.DataFrame({"time": [2.5], "flux": [0.99], "flux_err": [0.002], "inst_flag": [0]})
        tabbed = self.dataset("time\tflux\tflux_err\n2.5\t.99\t.002\n")
        assert_frame_equal(tabbed.load_dataset_content(delim_whitespace=False), expected)
        comma = self.dataset("2.5,.99,.002\n")
        assert_frame_equal(comma.load_dataset_content(delim_whitespace=False, sep=",", header=None), expected)

    def test_reader_rejects_conflicting_options_and_missing_columns(self) -> None:
        """Reject incompatible separators and missing scientific uncertainties."""
        dataset = self.dataset("time flux\n2.5 .99\n")
        with self.assertRaises(ValueError):
            dataset.load_dataset_content(sep=",")
        with self.assertRaisesRegex(ValueError, "flux_err is a mandatory column"):
            dataset.load_dataset_content()
