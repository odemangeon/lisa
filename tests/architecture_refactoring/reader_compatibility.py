"""Capture comparable R04b ingestion and science records using public readers.

Run once with each reader and pandas overlay, then compare the JSON outputs
byte for byte. The qualified R01 report is read-only and the fixture loaders
still verify the pinned configuration and observation hashes.
"""

import json

from lisa import Posterior

from .euler_cam import open_euler_cam
from .legacy_reference import HERE, evaluate, open_reference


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


def main() -> None:
    """Print strict JSON and require an exact match to the qualified R01 cases.

    Unlike the historical CLI, this comparison also accepts a candidate pandas
    overlay. It raises AssertionError on a changed case record or manifest
    commit. The output excludes environment metadata so it can be compared
    exactly across overlays.
    """
    inputs = json.loads((HERE / "reference_inputs.json").read_text())
    qualified = json.loads((HERE / "qualified_reference.json").read_text())
    if inputs["reference_commit"] != qualified["reference_commit"]:
        raise AssertionError("R01 input and report commits differ")

    science = {}
    ingestion = {}
    for case, fixture in inputs["cases"].items():
        science[case] = evaluate(case, fixture)
        if science[case] != qualified["cases"][case]:
            raise AssertionError(f"{case}: differs from the qualified R01 report")
        with open_reference(case, fixture) as (posterior, _, _):
            ingestion[case] = ingestion_snapshot(posterior)

    for visits in (1, 2):
        with open_euler_cam(visits) as (posterior, _, _):
            ingestion[f"euler-cam-{visits}"] = ingestion_snapshot(posterior)

    print(json.dumps({"science": science, "ingestion": ingestion}, allow_nan=False, sort_keys=True))


if __name__ == "__main__":
    main()
