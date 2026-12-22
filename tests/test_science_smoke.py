"""Synthetic numerical smoke tests; no study data or biological validation."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]


def load_module(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


verification = load_module('scientific_verification_smoke', 'scripts/verify_results.py')
window_model = load_module('window_model_smoke', 'code/retained/glucv2/model.py')


class ScientificSmoke(unittest.TestCase):
    def test_independent_hc3_matches_statsmodels_with_heteroscedasticity(self):
        rng = np.random.default_rng(80419)
        covariates = rng.normal(size=(91, 4))
        covariates[-1, 0] = 6.5
        x = np.column_stack([np.ones(len(covariates)), covariates])
        scale = .2 + .8 * np.abs(covariates[:, 0])
        y = x @ np.array([1.1, -.7, .4, .15, -.2]) + rng.normal(size=len(x)) * scale
        fitted = sm.OLS(y, x).fit(cov_type='HC3', use_t=False)
        for coefficient in range(x.shape[1]):
            with self.subTest(coefficient=coefficient):
                beta, se = verification.independent_hc3(x, y, coefficient)
                self.assertAlmostEqual(beta, fitted.params[coefficient], places=12)
                self.assertAlmostEqual(se, fitted.bse[coefficient], places=12)
        self.assertGreater(abs(fitted.bse[1] - sm.OLS(y, x).fit().bse[1]), .01)

    def test_window_likelihood_gradient_and_capacity_cancellation(self):
        rng = np.random.default_rng(7113)
        fractions = np.array([1, 2, 3, 5, 6, 7, 9, 10, 11])
        windows = np.repeat(np.arange(3), 3)
        effects = rng.normal(scale=.55, size=(46, 3))
        residual = effects[:, windows] + rng.normal(scale=.3, size=(46, 9))
        residual -= residual.mean(axis=0)
        model = window_model.WindowModel(residual, fractions, windows)
        for kind in ['full', 'capacity', 'capacity_diag']:
            with self.subTest(kind=kind):
                theta = model.start(kind)
                value, analytic = model.nll_grad(theta, kind)
                numerical = np.zeros_like(theta)
                for index in range(len(theta)):
                    step = np.zeros_like(theta)
                    step[index] = 1e-6
                    numerical[index] = (model.nll(theta + step, kind) - model.nll(theta - step, kind)) / 2e-6
                self.assertTrue(np.isfinite(value))
                np.testing.assert_allclose(analytic, numerical, rtol=2e-5, atol=2e-5)
        common = .6 * np.ones((3, 3))
        contrast = np.array([-1., 1., 0.])
        specific = np.diag([.1, .3, .2])
        self.assertAlmostEqual(window_model.contrast_var(common, contrast), 0., places=13)
        self.assertAlmostEqual(window_model.contrast_var(common + specific, contrast),
                               window_model.contrast_var(specific, contrast), places=13)
        self.assertAlmostEqual(window_model.decompose(common)['specific_share'], 0., places=13)

    def test_synthetic_humanislets_export_runs_end_to_end(self):
        """Exercise CSV joins, units, models, bootstrap, figures and source integrity."""
        rng = np.random.default_rng(90124)
        with tempfile.TemporaryDirectory(prefix='glucagon_science_smoke_') as folder:
            base = Path(folder)
            source, output = base / 'source', base / 'results'
            portals = source / 'Public_data_search_2026-11-23/portals'
            portals.mkdir(parents=True)
            (source / 'data_derived').mkdir()
            donors = pd.DataFrame(dict(
                record_id=[f'SYNTHETIC_{i:03d}' for i in range(82)],
                rrid=[f'RRID:SYNTHETIC_EXTERNAL_{i:03d}' for i in range(82)],
                diagnosis=['None'] * 65 + ['Type2'] * 12 + ['None'] * 5,
                donorage=rng.uniform(23, 76, 82),
                donorsex=['Male' if i % 2 else 'Female' for i in range(82)],
                bodymassindex=rng.uniform(19, 37, 82),
                hba1c=rng.uniform(4.6, 9.8, 82),
            ))
            rows = []
            for index, donor in donors.iterrows():


                glucose = ([5] if index < 77 else [1])
                if index < 30:
                    glucose += [1, 10]
                for concentration in glucose:
                    rows.append(dict(record_id=donor.record_id, cell_type='Alpha', glucose_mM=concentration,
                                     total_exocytosis_fF_pF_donor=95 - 4 * donor.hba1c + .12 * donor.donorage
                                     + 1.5 * concentration + rng.normal(0, 7)))
                if index < 77:
                    rows.append(dict(record_id=donor.record_id, cell_type='Beta', glucose_mM=5,
                                     total_exocytosis_fF_pF_donor=120 - 2 * donor.hba1c + rng.normal(0, 9)))
            electrophysiology = pd.DataFrame(rows)
            donors.to_csv(portals / 'table_donor.csv', index=False)
            electrophysiology.to_csv(portals / 'table_ephys_donor.csv', index=False)
            pd.DataFrame({'rrid': ['RRID:SYNTHETIC_LOCAL_DISTINCT']}).to_csv(
                source / 'data_derived/donors.tsv', sep='\t', index=False)

            plan = base / 'Analysis_plan.txt'
            plan.write_text('Synthetic software smoke-test fixture; no biological claims.\n', encoding='utf-8')
            plan.with_name('Analysis_plan_lock.json').write_text(json.dumps(dict(
                Plan=plan.name, SHA256=hashlib.sha256(plan.read_bytes()).hexdigest(),
                SyntheticSmokeTest=True)), encoding='utf-8')
            before = {p.relative_to(source).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                      for p in source.rglob('*') if p.is_file()}
            completed = subprocess.run([
                sys.executable, '-B', str(ROOT / 'code/analyse_humanislets.py'),
                '--source-root', str(source), '--output-dir', str(output), '--plan-file', str(plan),
            ], capture_output=True, text=True, timeout=90, env=dict(os.environ,
                OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', MPLBACKEND='Agg'))
            self.assertEqual(completed.returncode, 0, (completed.stdout + completed.stderr)[-5000:])
            report = json.loads((output / 'verification_results.json').read_text())
            self.assertEqual(report['passed'], report['total'])
            primary = json.loads((output / 'results.json').read_text())['primary']
            self.assertEqual(primary['n_donors'], 77)
            selected = electrophysiology.query("cell_type == 'Alpha' and glucose_mM == 5").merge(
                donors, on='record_id', validate='one_to_one')
            x = np.column_stack([np.ones(len(selected)), selected.hba1c * 10.929 / 10,
                                 selected.donorage, selected.donorsex.eq('Male'), selected.bodymassindex]).astype(float)
            direct = sm.OLS(selected.total_exocytosis_fF_pF_donor, x).fit(cov_type='HC3', use_t=False)
            self.assertAlmostEqual(primary['beta'], direct.params.iloc[1], places=10)
            self.assertAlmostEqual(primary['se'], direct.bse.iloc[1], places=10)
            self.assertEqual(len(pd.read_csv(output / 'primary_donor_bootstrap.tsv', sep='\t')), 5000)
            for suffix in ['svg', 'pdf', 'png']:
                self.assertGreater((output / f'HumanIslets_alpha_exocytosis.{suffix}').stat().st_size, 500)
            after = {p.relative_to(source).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                     for p in source.rglob('*') if p.is_file()}
            self.assertEqual(before, after)


if __name__ == '__main__':
    unittest.main()
