"""Data-protection checks use synthetic files and never require research inputs."""
import hashlib
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("prepare_inputs", ROOT / "scripts" / "prepare_local_inputs.py")
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class PrivateInputBoundaries(unittest.TestCase):
    def test_reject_repository_as_data_destination(self):
        with self.assertRaises(ValueError):
            MODULE.prepare(Path("unused"), ROOT / "private", Path("unused.json"))

    def test_reject_relative_path_escape(self):
        for unsafe in ("../escaped.tsv", "safe/../../escaped.tsv", "C:/outside.tsv", "/outside.tsv"):
            with self.subTest(path=unsafe), self.assertRaises(ValueError):
                MODULE.safe_relative(unsafe)

    def test_hash_mismatch_fails_before_any_copy(self):
        with tempfile.TemporaryDirectory() as directory:
            temp = Path(directory)
            project = temp / "project"
            project.mkdir()
            (project / "first.tsv").write_text("synthetic\n", encoding="utf-8")
            manifest = temp / "manifest.json"
            payload = (project / "first.tsv").read_bytes()
            records = [{"path": "first.tsv", "bytes": len(payload), "sha256": hashlib.sha256(payload).hexdigest()},
                       {"path": "absent.tsv", "bytes": 0, "sha256": "0" * 64}]
            manifest.write_text(json.dumps({"source": records, "evidence": []}), encoding="utf-8")
            destination = temp / "private_inputs"
            with self.assertRaises(ValueError):
                MODULE.prepare(project, destination, manifest)
            self.assertFalse(destination.exists(), "Failed preflight must not create a partially hydrated bundle")


if __name__ == "__main__":
    unittest.main()
