"""Capture comparable R04b ingestion and science records using public readers.

Run once with each reader and pandas overlay, then compare the JSON outputs
byte for byte. The qualified R01 report is read-only and the fixture loaders
still verify the pinned configuration and observation hashes.
"""

import argparse
from hashlib import sha256
import json

from lisa import Posterior

from .comparison import capture
from .euler_cam import open_euler_cam
from .legacy_probes import legacy_probes
from .legacy_reference import HERE, evaluate, open_reference


CORRECTED_REFERENCE = HERE / "corrected_reference_r15b.json"


def ingestion_snapshot(posterior: Posterior) -> list[dict]:
    """Return ordered dataset identities, tables and native observation arrays.

    Each table has one row per observation and retains all columns, including
    auxiliary columns and instrument flags. Times, observables and uncertainties
    retain the units and dtypes returned by the public dataset methods.
    """
    records = []
    for dataset in posterior.dataset_db.get_datasets():
        table = dataset.load_dataset_content()
        arrays = {
            "time": dataset.get_time(),
            "observable": dataset.get_data(),
            "uncertainty": dataset.get_data_err(),
        }
        records.append({
            "dataset": dataset.dataset_name,
            "filename": dataset.filename,
            "instrument": dataset.instrument.get_name(),
            "instrument_category": dataset.instrument.full_category,
            "table": table.to_dict(orient="split"),
            "dtypes": [str(dtype) for dtype in table.dtypes],
            "arrays": {
                name: {"dtype": str(array.dtype), "values": array.tolist()}
                for name, array in arrays.items()
            },
        })
    return records


def photometric_fingerprint(posterior: Posterior, point: dict[str, float]) -> str:
    """Hash the LC observation-time means and named prediction grids at a named point."""
    probes = legacy_probes(posterior)
    selected = {name: probe for name, probe in probes.items() if name.startswith("prediction/LC_")}
    observed = capture({"observed": probes["observed"]}, point)["observed"].value
    output = {"means": {name: view["mean"].tolist() for name, view in observed.items() if name.startswith("LC_")}}
    output["predictions"] = {
        name: [array.tolist() if array is not None else None for array in item.value]
        for name, item in capture(selected, point).items()
    }
    return sha256(json.dumps(output, sort_keys=True, allow_nan=False).encode()).hexdigest()


def main() -> None:
    """Print strict JSON and require an exact match to the selected scientific reference.

    Both modes use the immutable hash-verified input manifest. Historical
    mode retains the original R01 checks. Corrected mode checks R15b results
    and the unchanged photometric prediction fingerprint on either overlay.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", choices=("historical", "corrected"), default="historical")
    args = parser.parse_args()
    corrected = args.reference == "corrected"
    inputs = json.loads((HERE / "reference_inputs.json").read_text())
    path = CORRECTED_REFERENCE if corrected else HERE / "qualified_reference.json"
    qualified = json.loads(path.read_text())
    if inputs["reference_commit"] != qualified["reference_commit"]:
        raise AssertionError("R01 input and report commits differ")

    science = {}
    ingestion = {}
    for case, fixture in inputs["cases"].items():
        expected = qualified["cases"][case]
        comparison_fixture = dict(fixture, planning_results=expected["results"]) if corrected else fixture
        science[case] = evaluate(case, comparison_fixture)
        if science[case] != expected:
            raise AssertionError(f"{case}: differs from {path.name}")
        with open_reference(case, fixture) as (posterior, _, _):
            ingestion[case] = ingestion_snapshot(posterior)
            if corrected and case == "wasp-151":
                fingerprint = photometric_fingerprint(posterior, fixture["named_vector"])
                if fingerprint != qualified["wasp_151_photometric_sha256"]:
                    raise AssertionError("WASP-151: photometric predictions differ from the historical path")

    for visits in (1, 2):
        with open_euler_cam(visits) as (posterior, _, _):
            ingestion[f"euler-cam-{visits}"] = ingestion_snapshot(posterior)

    if corrected:
        digest = sha256(json.dumps(ingestion, sort_keys=True, allow_nan=False).encode()).hexdigest()
        if digest != qualified["historical_ingestion_sha256"]:
            raise AssertionError("Parsed observations or ingestion metadata differ from the historical reader")
    print(json.dumps({"science": science, "ingestion": ingestion}, allow_nan=False, sort_keys=True))


if __name__ == "__main__":
    main()
