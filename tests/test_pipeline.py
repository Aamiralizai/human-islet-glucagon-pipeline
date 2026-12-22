"""Data-free safety checks for publication and portable repository execution."""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('runner', ROOT / 'run_pipeline.py')
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)


class PipelineSafety(unittest.TestCase):
    def test_repository_rejects_local_data_and_results(self):
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder)
            for key in ['source', 'evidence', 'output', 'reference']:
                locations = dict(source=base / 'source', evidence=base / 'evidence',
                                 output=base / 'results', reference=base / 'reference')
                locations[key] = ROOT / 'must-never-be-used'
                with self.subTest(location=key), self.assertRaises(ValueError):
                    runner.validate_locations(**locations)

    def test_inputs_and_outputs_cannot_overlap(self):
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder)
            for output in [base / 'source', base / 'source/results', base]:
                with self.subTest(output=str(output)), self.assertRaises(ValueError):
                    runner.validate_locations(base / 'source', base / 'evidence', output)

    def test_manifests_are_portable_and_complete(self):
        inputs = json.loads((ROOT / 'manifests/scientific_inputs.json').read_text())
        self.assertEqual(len(inputs['source']), 198)
        self.assertEqual(len(inputs['evidence']), 45)
        for row in inputs['source'] + inputs['evidence']:
            self.assertNotIn('\\', row['path'])
            self.assertNotIn('..', Path(row['path']).parts)
            self.assertNotIn(':', row['path'])
            self.assertEqual(len(row['sha256']), 64)
        expected = json.loads((ROOT / 'manifests/expected_outputs.json').read_text())['tables']
        self.assertEqual(len(expected), 72)
        self.assertEqual(len({row['path'] for row in expected}), 72)


if __name__ == '__main__':
    unittest.main()
