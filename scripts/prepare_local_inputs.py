"""Copy authorized local inputs to a private directory outside this repository.

This helper never downloads or republishes data. Obtain each source through its
provider and follow the provider's terms before assembling a local input bundle.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
from pathlib import Path, PurePosixPath

REPOSITORY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY))
from release_inputs import load_input_manifest, private_file


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def within(path: Path, root: Path) -> bool:
    return path == root or root in path.parents


def safe_relative(value: str) -> Path:
    pure = PurePosixPath(value.replace("\\", "/"))
    if pure.is_absolute() or ".." in pure.parts or ":" in value:
        raise ValueError(f"Unsafe relative input path: {value}")
    return Path(*pure.parts)


def prepare(project_root: Path, destination: Path, manifest_path: Path, roles_path: Path | None = None) -> dict:
    project_root = project_root.resolve()
    destination = destination.resolve()
    if within(destination, REPOSITORY) or within(REPOSITORY, destination):
        raise ValueError("Choose a private destination outside the repository and its ancestors.")
    package = project_root / "Submission_revision_r4_2026-11-24"
    source_roots = [package / "frozen_source", project_root]
    evidence_roots = [package / "pipeline" / "evidence_inputs"]
    spec = load_input_manifest(manifest_path)
    roles_path = private_file(roles_path or manifest_path.with_name("donor_roles.json"))
    private_configs = [(private_file(manifest_path), destination / "scientific_inputs_private.json"),
                       (roles_path, destination / "donor_roles.json")]
    for source_config, target in private_configs:
        if not source_config.is_file():
            raise ValueError(f"Missing authorized configuration: {source_config.name}")
        if target.exists() and sha256(source_config) != sha256(target):
            raise ValueError(f"Refusing to replace a different local file: {target}")
    planned = []
    missing = []
    for category, roots in (("source", source_roots), ("evidence", evidence_roots)):
        for item in spec[category]:
            rel = safe_relative(item["path"])
            candidates = [(root / rel).resolve() for root in roots]
            valid = [path for path in candidates if path.is_file()
                     and path.stat().st_size == item["bytes"]
                     and sha256(path) == item["sha256"]]
            if not valid:
                missing.append(f"{category}/{item['path']}")
                continue
            target = (destination / category / rel).resolve()
            if not within(target, destination):
                raise ValueError("Input path escaped the private destination.")
            if target.exists() and (not target.is_file() or sha256(target) != item["sha256"]):
                raise ValueError(f"Refusing to replace a different local file: {target}")
            planned.append((valid[0], target, category, item))
    if missing:
        raise ValueError("Missing or altered authorized inputs (nothing copied):\n" + "\n".join(missing))
    for original, target, _, _ in planned:
        if target == original:
            raise ValueError("Destination overlaps an input file.")
        target.parent.mkdir(parents=True, exist_ok=True)
        if not target.exists():
            shutil.copy2(original, target)
    records = []
    for original, target, category, item in planned:
        if sha256(original) != item["sha256"] or sha256(target) != item["sha256"]:
            raise RuntimeError(f"Input integrity check failed: {category}/{item['path']}")
        records.append({"path": f"{category}/{item['path']}", "sha256": item["sha256"],
                        "bytes": item["bytes"]})
    report = {"status": "passed", "source_files": len(spec["source"]),
              "evidence_files": len(spec["evidence"]),
              "redistribution": "Private local use only; not part of the GitHub upload.",
              "manifest_sha256": sha256(manifest_path), "files": records}
    destination.mkdir(parents=True, exist_ok=True)
    for source_config, target in private_configs:
        if not target.exists():
            shutil.copy2(source_config, target)
    (destination / "preparation_report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, required=True,
                        help="Local project containing the verified r4 frozen-input package.")
    parser.add_argument("--destination", type=Path, required=True,
                        help="Private destination outside github_upload; creates source/ and evidence/.")
    parser.add_argument("--input-manifest", type=Path, help="Authorized complete input inventory")
    parser.add_argument("--donor-roles", type=Path, help="Authorized cohort and calibration selectors")
    args = parser.parse_args()
    default = args.project_root / "R5_revision_2026-12-16/private_reproduction/scientific_inputs_private.json"
    try:
        report = prepare(args.project_root, args.destination,
                         args.input_manifest or default, args.donor_roles)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(2, str(error) + "\n")
    print(f"Verified {report['source_files']} source inputs and {report['evidence_files']} evidence fixtures.")
    print("Private inputs are ready outside the GitHub upload folder.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
