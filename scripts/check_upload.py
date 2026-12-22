"""Verify the exact public upload file set, integrity and high-confidence exclusions."""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = "PUBLIC_FILE_MANIFEST.json"
FORBIDDEN_EXTENSIONS = {".docx", ".doc", ".xlsx", ".xls", ".rds", ".pkl", ".pickle",
                        ".parquet", ".zip", ".7z", ".gz", ".pem", ".key"}
FORBIDDEN_DIRECTORIES = {".git", "__pycache__", ".venv", "venv", "local_data", "private",
                         "data_external", "data_derived", "frozen_source", "evidence_inputs"}
SECRET_PATTERNS = [
    re.compile(r"AKIA[0-9A-Z]{16}"),
    re.compile(r"gh[pousr]_[A-Za-z0-9]{25,}"),
    re.compile(r"github_pat_[A-Za-z0-9_]{40,}"),
    re.compile(r"sk-[A-Za-z0-9_-]{40,}"),
    re.compile(r"-----BEGIN (?:RSA |EC |OPENSSH )?PRIVATE KEY-----"),
]
DONOR_PATTERNS = [
    re.compile(r"\b(?:HPAP|HIPP|IIDP)[-_ ]?\d{2,5}\b", re.I),
    re.compile(r"\bSAMN\d{6,}\b", re.I),
    re.compile(r"\b(?:exclud\w*[-_ ]*(?:donor[-_ ]*)?0\d\d|(?:discrepant|duplicate)0\d\d)\b", re.I),
]


def check(root: Path = ROOT) -> list[str]:
    errors = []
    manifest_path = root / MANIFEST
    if not manifest_path.is_file():
        return [f"Missing {MANIFEST}"]
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    expected = {item["path"]: item for item in manifest["files"]}
    actual = {p.relative_to(root).as_posix(): p for p in root.rglob("*") if p.is_file()
              and p != manifest_path and ".git" not in p.relative_to(root).parts}
    for rel in sorted(set(actual) - set(expected)):
        errors.append(f"Unreviewed file: {rel}")
    for rel in sorted(set(expected) - set(actual)):
        errors.append(f"Missing file: {rel}")
    for rel, path in actual.items():
        if path.is_symlink():
            errors.append(f"Symbolic link is not allowed: {rel}")
        if path.suffix.lower() in FORBIDDEN_EXTENSIONS or any(part in FORBIDDEN_DIRECTORIES for part in Path(rel).parts):
            errors.append(f"Excluded private/generated file type or directory: {rel}")
        if path.name == ".env" or path.name.startswith(".env."):
            errors.append(f"Environment secret file: {rel}")
        if path.suffix.lower() in {".tsv", ".csv"} and not rel.startswith("reference_results/"):
            errors.append(f"Tabular research data outside reviewed aggregate results: {rel}")
        data = path.read_bytes()
        if len(data) > 10 * 1024 * 1024:
            errors.append(f"Unexpected file larger than 10 MiB: {rel}")
        item = expected.get(rel)
        if item and (len(data) != item["bytes"] or hashlib.sha256(data).hexdigest() != item["sha256"]):
            errors.append(f"File differs from the reviewed manifest: {rel}")
        try:
            content = data.decode("utf-8-sig")
        except UnicodeDecodeError:
            continue
        if any(pattern.search(content) for pattern in SECRET_PATTERNS):
            errors.append(f"Potential access credential: {rel}")
        if any(pattern.search(content) or pattern.search(rel) for pattern in DONOR_PATTERNS):
            errors.append(f"Potential source donor identifier: {rel}")
    return errors


def main() -> int:
    errors = check()
    if errors:
        print("Public upload checks failed:\n" + "\n".join(errors))
        return 1
    print("Public file manifest, file exclusions and credential-pattern checks passed.")
    print("This automated check supplements the manual data-content review.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
