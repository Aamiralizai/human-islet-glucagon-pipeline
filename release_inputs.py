"""Locate authorized input declarations and cohort selectors outside the public checkout."""
import json
import os
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def private_file(path):
    path = Path(path).resolve()
    if path.is_relative_to(ROOT):
        raise ValueError("Private input files belong outside the GitHub checkout.")
    return path


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def load_input_manifest(path):
    public = read_json(ROOT / "manifests/scientific_inputs.json")
    supplied = read_json(private_file(path))
    for group in ("source", "evidence"):
        actual, declared = supplied[group], public[group]
        if len(actual) != len(declared):
            raise ValueError(f"Private {group} inventory has a different number of entries.")
        for row, public_row in zip(actual, declared):
            if any(row[k] != public_row[k] for k in ("sha256", "bytes", "kind")):
                raise ValueError(f"Private {group} inventory does not match the published checksums.")
            if not public_row.get("private_path") and row["path"] != public_row["path"]:
                raise ValueError(f"Private {group} inventory has a different public path.")
    return supplied


@lru_cache(maxsize=None)
def read_roles(path):
    return read_json(path)


def donor_role(key):
    location = os.environ.get("GLUCAGON_PRIVATE_ROLES")
    if not location:
        raise ValueError("Set GLUCAGON_PRIVATE_ROLES to the authorized donor_roles.json file.")
    return read_roles(private_file(location))[key]


def calibration_donors():
    donors = tuple(donor_role("calibration_libraries"))
    if len(donors) != 4 or len(set(donors)) != 4:
        raise ValueError("The four frozen calibration libraries must be distinct.")
    return donors
