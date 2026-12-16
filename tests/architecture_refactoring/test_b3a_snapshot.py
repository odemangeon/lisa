"""Qualify configured scientific persistence and source-independent reconstruction."""

from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from lisa import Posterior
from lisa.sampling.snapshot import canonical_json, read_manifest, read_snapshot, write_snapshot

from .test_b2a_spline import named_point, spline_fixture


class SnapshotTests(unittest.TestCase):
    """Cover ordered spline scientific records and invalid persisted inputs."""

    def test_roundtrip_without_sources(self) -> None:
        """After input deletion, recover exactly the resolved layout and scores in a new interpreter."""
        with TemporaryDirectory() as output:
            directory = Path(output)
            with spline_fixture() as (config, sections):
                posterior = Posterior.from_config(config, backend="configured")
                theta = np.array([named_point()[name] for name in posterior.layout.names])
                expected = posterior.with_blobs(theta)
                manifest = write_snapshot(directory, posterior.spec, sources=posterior.sources)
                np.testing.assert_equal(len(posterior.sources.observations), 8)
            self.assertFalse(config.exists())
            self.assertFalse(Path(sections["data_folder"]).exists())
            self.assertEqual(read_snapshot(directory), posterior.spec)
            self.assertEqual(read_manifest(directory), manifest)
            with np.load(directory / "observations.npz", allow_pickle=False) as archive:
                self.assertEqual(archive[archive.files[0]].dtype, posterior.spec.datasets[0].columns[0].values.dtype)
            command = (
                "import json, sys, numpy as np; from lisa.sampling.snapshot import read_snapshot; "
                "from lisa.posterior.core.configured_posterior import ConfiguredPosterior; "
                "engine = ConfiguredPosterior(read_snapshot(sys.argv[1])); "
                "print(json.dumps(engine.with_blobs(np.array(json.loads(sys.argv[2])))))"
            )
            result = subprocess.check_output([sys.executable, "-c", command, output, json.dumps(theta.tolist())],
                                             text=True, cwd=output)
            np.testing.assert_array_equal(json.loads(result.splitlines()[-1]), expected)

    def test_invalid_records(self) -> None:
        """Reject unknown schemas, changed metadata, inconsistent layouts and damaged observations."""
        with TemporaryDirectory() as tmp, spline_fixture() as (config, _):
            directory = Path(tmp)
            manifest = write_snapshot(directory, Posterior.from_config(config, backend="configured").spec)
            path = directory / "manifest.json"
            original = path.read_text()
            manifest["science"]["schema"] = "lisa.configured-science/999"
            path.write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError, "Unsupported"):
                read_snapshot(directory)
            manifest = json.loads(original)
            manifest["science"]["parameters"][0]["unit"] = "fortnight"
            path.write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError, "identity mismatch"):
                read_snapshot(directory)
            manifest["scientific_identity"] = sha256(canonical_json(manifest["science"])).hexdigest()
            path.write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError, "layout"):
                read_snapshot(directory)
            path.write_text(original)
            with (directory / "observations.npz").open("ab") as archive:
                archive.write(b"changed")
            with self.assertRaisesRegex(ValueError, "integrity"):
                read_snapshot(directory)
