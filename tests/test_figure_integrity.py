"""Synthetic checks for detecting altered or rasterized publication figures."""
import hashlib
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location('figure_verification', ROOT / 'scripts/verify_results.py')
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def render_fixture(folder, raster=False):
    """A fabricated two-panel chart, independent of any research inputs."""
    with plt.rc_context({'svg.fonttype': 'none'}):
        figure, axes = plt.subplots(1, 2, figsize=(3, 2))
        for ax, letter in zip(axes, 'ab'):
            if raster:
                ax.imshow([[0, 1], [1, 0]], cmap='gray')
            else:
                ax.plot([0, 1], [0, 1])
            ax.text(.02, .94, letter, transform=ax.transAxes, fontweight='bold')
        outputs = []
        for suffix in ['svg', 'pdf', 'png']:
            path = folder / ('Synthetic.' + suffix)
            figure.savefig(path, dpi=300)
            outputs.append(dict(file=path.name, bytes=path.stat().st_size,
                                sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        plt.close(figure)
    report = dict(figure_count=1, figures=[dict(figure='Synthetic', panel_labels=['a', 'b'],
                  panels={'a': 'Fabricated software-test fixture', 'b': 'Fabricated software-test fixture'}, outputs=outputs)])
    (folder/'figure_manifest.json').write_text(json.dumps(report), encoding='utf-8')
    return report


class PublicationFigureIntegrity(unittest.TestCase):
    def test_vector_render_passes_and_file_tampering_is_detected(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            render_fixture(folder)
            verified = MODULE.check_publication_manifest(folder, {'Synthetic': 'ab'})
            self.assertTrue(verified['passed'], verified['errors'])
            path = folder/'Synthetic.svg'
            path.write_bytes(path.read_bytes() + b'\n ')
            altered = MODULE.check_publication_manifest(folder, {'Synthetic': 'ab'})
            self.assertFalse(altered['passed'])
            self.assertTrue(any('hash/size' in error for error in altered['errors']))

    def test_raster_content_and_missing_panel_metadata_are_detected(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            report = render_fixture(folder, raster=True)
            report['figures'][0]['panel_labels'] = ['a']
            (folder/'figure_manifest.json').write_text(json.dumps(report), encoding='utf-8')
            checked = MODULE.check_publication_manifest(folder, {'Synthetic': 'ab'})
            self.assertFalse(checked['passed'])
            self.assertTrue(any('embedded raster' in error for error in checked['errors']))
            self.assertTrue(any('manifest panel labels' in error for error in checked['errors']))


if __name__ == '__main__':
    unittest.main()
