"""Frozen Analysis2: donor-level calcium-conditioned alpha-cell exocytosis."""
from pathlib import Path
from datetime import datetime, timezone
import json
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from common import (BASE, PER10, sha256, write_json, rcs_nonlinear, fit_hc3,
                    fixed_design_diagnostics, adjusted_curve)

PLAN_SHA256 = '75b188dac49e3ed179ec2a8480595d9ff4d6e1b0cbe47337e199a35b298a0ce6'
DATA = BASE / 'data'
OUT = BASE / 'results/analysis2'
EXO = 'total_exocytosis_fF_pF_donor'
CA = 'calcium_entry_pC_pF_donor'
SIZE = 'cell_size_pF_donor'
PHYS = [EXO, CA, SIZE]
KEYS = ['record_id', 'cell_type', 'glucose_mM']
TERMS = ['hba1c10', 'calcium_density', 'cell_size_pF', 'age', 'male', 'bmi']
SOURCE_FILES = ['HumanIslets_donor.csv', 'HumanIslets_ephys_donor.csv',
                'HumanIslets_public_ephys_cell.csv',
                'coupling_preflight_primary_donors.tsv', 'coupling_preflight_paired_cells.tsv']


def verify_sources():
    if sha256(BASE / 'plans/Analysis_plan.txt') != PLAN_SHA256:
        raise ValueError('Frozen analysis plan differs; no association is authorized by this script.')
    manifest = json.loads((DATA / 'source_manifest.json').read_text(encoding='utf-8-sig'))
    by_path = {record['path']: record for record in manifest['files']}
    checked = []
    for name in SOURCE_FILES:
        path = DATA / name
        record = by_path['data/' + name]
        if path.stat().st_size != record['bytes'] or sha256(path) != record['sha256']:
            raise ValueError('Frozen source mismatch: ' + name)
        checked.append({'path': 'data/' + name, 'bytes': record['bytes'], 'sha256': record['sha256']})
    return checked


def prepare_data():
    donor = pd.read_csv(DATA / 'HumanIslets_donor.csv', keep_default_na=False, na_values=['NA', ''])
    ephys = pd.read_csv(DATA / 'HumanIslets_ephys_donor.csv')
    cells = pd.read_csv(DATA / 'HumanIslets_public_ephys_cell.csv')
    frozen = pd.read_csv(DATA / 'coupling_preflight_primary_donors.tsv', sep='\t')
    frozen_cells = pd.read_csv(DATA / 'coupling_preflight_paired_cells.tsv', sep='\t')
    if not donor.record_id.is_unique or ephys.duplicated(KEYS).any():
        raise ValueError('Donor or donor-condition identity is ambiguous.')
    if cells.duplicated(KEYS + ['cell_id']).any():
        raise ValueError('Cell identifiers are duplicated within donor-condition.')
    alpha = ephys.loc[ephys.cell_type.eq('Alpha')].merge(donor, on='record_id', how='left', validate='many_to_one')
    five = alpha.loc[alpha.glucose_mM.eq(5)].copy()
    reason_fields = {
        'adult': five.donorage.ge(18),
        'reported_control_or_Type2': five.diagnosis.isin(['None', 'Type2']),
        'recorded_sex': five.donorsex.isin(['Male', 'Female']),
        'finite_clinical': np.isfinite(five[['hba1c', 'donorage', 'bodymassindex']]).all(axis=1),
        'finite_joint_physiology': np.isfinite(five[PHYS]).all(axis=1),
    }
    eligibility = five[['record_id', 'rrid', 'diagnosis', 'hba1c', 'donorage', 'donorsex', 'bodymassindex']].copy()
    for name, mask in reason_fields.items():
        eligibility[name] = np.asarray(mask, dtype=bool)
    eligibility['eligible'] = eligibility[list(reason_fields)].all(axis=1)
    selected = five.loc[eligibility.eligible].copy()
    if len(selected) != 65 or set(selected.record_id) != set(frozen.donor):
        raise ValueError('Canonical 65-donor cohort does not match the frozen outcome-blind eligibility cache.')
    for source_col, fixed_col in [(EXO, 'exo_density_fF_pF'), (CA, 'ca_density_pC_pF'),
                                  (SIZE, 'size_pF'), ('hba1c', 'hba1c'),
                                  ('donorage', 'age'), ('bodymassindex', 'bmi')]:
        actual = selected.set_index('record_id')[source_col].sort_index()
        expected = frozen.set_index('donor')[fixed_col].sort_index()
        if not np.allclose(actual, expected, atol=1e-10, rtol=1e-10):
            raise ValueError('Frozen canonical feature differs: ' + source_col)

    paired = cells.loc[cells.cell_type.eq('Alpha') & cells.glucose_mM.eq(5)
                       & cells.record_id.isin(selected.record_id)
                       & np.isfinite(cells[PHYS]).all(axis=1)].copy()
    paired = paired.sort_values(['record_id', 'cell_id']).reset_index(drop=True)
    compare_columns = ['record_id', 'cell_id', 'cell_type', 'glucose_mM']
    if (len(paired) != 519 or
        not paired[compare_columns].equals(frozen_cells.sort_values(['record_id', 'cell_id'])[compare_columns].reset_index(drop=True))):
        raise ValueError('Frozen 519 same-cell records differ.')
    for field in PHYS:
        expected = frozen_cells.sort_values(['record_id', 'cell_id'])[field].to_numpy()
        if not np.allclose(paired[field].to_numpy(), expected, atol=1e-10, rtol=1e-10):
            raise ValueError('Frozen paired-cell measurement differs: ' + field)

    paired['absolute_exocytosis_fF'] = paired[EXO] * paired[SIZE]
    paired['absolute_calcium_entry_pC'] = paired[CA] * paired[SIZE]
    aggregate = paired.groupby('record_id')[PHYS + ['absolute_exocytosis_fF', 'absolute_calcium_entry_pC']].mean()
    aggregate['paired_cell_count'] = paired.groupby('record_id').size()
    canonical = selected.set_index('record_id').sort_index()
    for field in PHYS:
        if not np.allclose(canonical[field], aggregate[field].reindex(canonical.index), atol=1e-8, rtol=1e-8):
            raise ValueError('Same-cell means do not reconstruct the archived measurement: ' + field)
    features = canonical[['rrid', 'diagnosis', 'hba1c', 'donorage', 'donorsex', 'bodymassindex', EXO, CA, SIZE]].rename(columns={
        'diagnosis': 'reported_diagnosis', 'donorage': 'age', 'bodymassindex': 'bmi',
        EXO: 'exo_density', CA: 'calcium_density', SIZE: 'cell_size_pF'})
    features['male'] = features.donorsex.map({'Male': 1, 'Female': 0})
    features['hba1c10'] = (features.hba1c - 5.7) / PER10
    features['paired_cell_count'] = aggregate.paired_cell_count.reindex(features.index)
    features['absolute_exocytosis_fF'] = aggregate.absolute_exocytosis_fF.reindex(features.index)
    features['absolute_calcium_entry_pC'] = aggregate.absolute_calcium_entry_pC.reindex(features.index)
    calcium_mean = float(features.calcium_density.mean())
    calcium_knots = np.quantile(features.calcium_density, [.1, .5, .9]).tolist()
    features['calcium_centered'] = features.calcium_density - calcium_mean
    features['hba1c10_by_calcium_centered'] = features.hba1c10 * features.calcium_centered
    features['calcium_rcs_nonlinear'] = rcs_nonlinear(features.calcium_density, calcium_knots)
    features['exo_asinh_scale1'] = np.arcsinh(features.exo_density)
    features['calcium_asinh_scale01'] = np.arcsinh(features.calcium_density / .1)
    features.index.name = 'donor'
    source_counts = {
        'production_donor_rows': len(donor), 'production_ephys_rows': len(ephys),
        'production_Alpha_rows_all_glucose': len(alpha), 'production_Alpha_rows_5mM': len(five),
        'primary_donors': len(features), 'primary_reported_diagnosis': features.reported_diagnosis.value_counts().to_dict(),
        'primary_hba1c_range_percent': [float(features.hba1c.min()), float(features.hba1c.max())],
        'complete_paired_cells': len(paired), 'all_65_archived_means_reconciled': True,
        'single_cell_donors': int(features.paired_cell_count.eq(1).sum()),
        'two_cell_donors': int(features.paired_cell_count.eq(2).sum()),
        'at_least_three_cell_donors': int(features.paired_cell_count.ge(3).sum()),
        'at_least_three_cell_diagnosis': features.loc[features.paired_cell_count.ge(3), 'reported_diagnosis'].value_counts().to_dict(),
        'primary_cell_exocytosis_exact_zeros': int(paired[EXO].eq(0).sum()),
        'primary_cell_exocytosis_negative': int(paired[EXO].lt(0).sum()),
        'primary_cell_calcium_exact_zeros': int(paired[CA].eq(0).sum()),
        'primary_cell_calcium_negative': int(paired[CA].lt(0).sum()),
        'primary_cell_size_nonpositive': int(paired[SIZE].le(0).sum()),
        'calcium_center': calcium_mean, 'nonlinear_calcium_knots': calcium_knots,
        'sex_coding': 'Recorded Male=1/Female=0; no diagnosis derived from HbA1c.',
    }
    return features, paired, eligibility, source_counts


def coefficient_records(fit, model_id, method):
    interval = fit.conf_int()
    return [{'model_id': model_id, 'term': term, 'method': method,
             'beta': float(fit.params[term]), 'se': float(fit.bse[term]),
             'ci_low': float(interval.loc[term, 0]), 'ci_high': float(interval.loc[term, 1]),
             'p': float(fit.pvalues[term])} for term in fit.params.index]


def run():
    sources = verify_sources()
    OUT.mkdir(parents=True, exist_ok=True)
    features, cells, eligibility, counts = prepare_data()
    features.to_csv(OUT / 'donor_features.tsv', sep='\t')
    cells.to_csv(OUT / 'same_paired_cells.tsv', sep='\t', index=False)
    eligibility.to_csv(OUT / 'eligibility.tsv', sep='\t', index=False)
    write_json(OUT / 'source_and_eligibility_counts.json', {'source_hashes': sources, **counts})
    marker = BASE / 'qa/analysis2_first_execution.json'
    marker.parent.mkdir(exist_ok=True)
    if marker.exists():
        first = json.loads(marker.read_text(encoding='utf-8'))
        if first['plan_sha256'] != PLAN_SHA256:
            raise ValueError('First-execution plan differs.')
    else:
        first = {'recorded_utc': datetime.now(timezone.utc).isoformat(), 'plan_sha256': PLAN_SHA256,
                 'stage': 'Before first new Analysis2 association fit; selection/transformations completed outcome-blind.',
                 'primary_donors': len(features), 'primary_features_sha256': sha256(OUT / 'donor_features.tsv')}
        write_json(marker, first)
    records, coefficients, stopped = [], [], []

    def fit_model(model_id, label, data, outcome, terms, target='hba1c10', family='fixed_sensitivity'):
        try:
            rec, fit, X, y = fit_hc3(data, outcome, terms, label, target)
            rec.update(model_id=model_id, status='fitted', family=family)
            records.append(rec)
            coefficients.extend(coefficient_records(fit, model_id, rec['method']))
            return rec, fit, X, y
        except ValueError as exc:
            rec = {'model_id': model_id, 'analysis': label, 'outcome': outcome, 'term': target,
                   'status': 'stopped_at_model_gate', 'family': family, 'reason': str(exc), 'n': len(data)}
            records.append(rec); stopped.append(rec)
            return None

    primary = fit_model('A2_PRIMARY_CONDITIONAL', 'Primary: calcium-conditioned exocytosis',
                        features, 'exo_density', TERMS, family='primary')
    if primary is None:
        pd.DataFrame(records).to_csv(OUT / 'models.tsv', sep='\t', index=False)
        write_json(OUT / 'summary.json', {'status': 'STOP: primary model gate failed', 'models': records,
                                         'first_association_execution': first, 'plan_sha256': PLAN_SHA256})
        return
    rec, fit, X, y = primary
    fit_model('A2_SECONDARY_HB_CA_INTERACTION', 'Secondary: HbA1c-by-calcium interaction',
              features, 'exo_density', TERMS + ['hba1c10_by_calcium_centered'],
              target='hba1c10_by_calcium_centered', family='secondary')
    fit_model('A2_SENS_SAME_COHORT_NO_CA', 'Sensitivity: omit calcium on identical 65 donors',
              features, 'exo_density', [t for t in TERMS if t != 'calcium_density'])
    fit_model('A2_SENS_ABSOLUTE_SAME_CELL', 'Sensitivity: absolute units reconstructed per cell',
              features, 'absolute_exocytosis_fF', ['hba1c10', 'absolute_calcium_entry_pC', 'cell_size_pF', 'age', 'male', 'bmi'])
    fit_model('A2_SENS_AT_LEAST_THREE_CELLS', 'Sensitivity: at least three paired cells per donor',
              features.loc[features.paired_cell_count.ge(3)], 'exo_density', TERMS)
    fit_model('A2_SENS_NONLINEAR_CA', 'Sensitivity: restricted-cubic calcium adjustment',
              features, 'exo_density', TERMS + ['calcium_rcs_nonlinear'])
    fit_model('A2_SENS_ASINH', 'Sensitivity: fixed asinh exocytosis and calcium scales',
              features, 'exo_asinh_scale1', ['hba1c10', 'calcium_asinh_scale01', 'cell_size_pF', 'age', 'male', 'bmi'])

    huber_id = 'A2_SENS_HUBER_H1'
    robust = sm.RLM(y, X, M=sm.robust.norms.HuberT()).fit(cov='H1', maxiter=1000, tol=1e-8)
    interval = robust.conf_int().loc['hba1c10']
    huber_record = {'model_id': huber_id, 'analysis': 'Sensitivity: HuberT H1 normal inference',
        'outcome': 'exo_density', 'term': 'hba1c10', 'method': 'HuberT_H1_normal',
        'status': 'fitted', 'family': 'fixed_sensitivity', 'n': len(features),
        'parameters': X.shape[1], 'rank': int(np.linalg.matrix_rank(X)),
        'residual_df': int(len(features)-X.shape[1]), 'beta': float(robust.params.hba1c10),
        'se': float(robust.bse.hba1c10), 'ci_low': float(interval.iloc[0]), 'ci_high': float(interval.iloc[1]),
        'p': float(robust.pvalues.hba1c10), 'terms': ';'.join(TERMS),
        'iterations': int(robust.fit_history['iteration'])}
    records.append(huber_record)
    coefficients.extend(coefficient_records(robust, huber_id, huber_record['method']))
    pd.DataFrame(records).to_csv(OUT / 'models.tsv', sep='\t', index=False)
    pd.DataFrame(coefficients).to_csv(OUT / 'all_coefficients.tsv', sep='\t', index=False)

    diagnostics, boot, loo, influence = fixed_design_diagnostics(fit, X, y, features.index, 'hba1c10')
    boot.to_csv(OUT / 'donor_bootstrap.tsv', sep='\t', index=False)
    loo.to_csv(OUT / 'leave_one_donor_out.tsv', sep='\t', index=False)
    influence.to_csv(OUT / 'primary_influence.tsv', sep='\t', index=False)
    nuisance = X.drop(columns='hba1c10').to_numpy()
    exposure = features.hba1c10.to_numpy()
    exposure_residual = exposure - nuisance @ np.linalg.lstsq(nuisance, exposure, rcond=None)[0]
    outcome_residual = np.asarray(y) - nuisance @ np.linalg.lstsq(nuisance, np.asarray(y), rcond=None)[0]
    partial = features[['hba1c', 'reported_diagnosis', 'paired_cell_count']].copy()
    partial['hba1c10_residual'] = exposure_residual
    partial['exocytosis_residual_fF_pF'] = outcome_residual
    partial['fitted_partial_response'] = exposure_residual * rec['beta']
    partial.to_csv(OUT / 'primary_partial_residuals.tsv', sep='\t')
    grid = np.linspace(features.hba1c.min(), features.hba1c.max(), 121)
    curve_design = pd.DataFrame({term: np.repeat(float(features[term].mean()), len(grid)) for term in TERMS})
    curve_design['hba1c10'] = (grid-5.7)/PER10
    curve_design = sm.add_constant(curve_design, has_constant='add')[list(X.columns)]
    curve = adjusted_curve(fit, curve_design, grid)
    curve.to_csv(OUT / 'primary_adjusted_HbA1c_curve.tsv', sep='\t', index=False)
    density = features[['hba1c', 'reported_diagnosis', 'paired_cell_count']]
    density.to_csv(OUT / 'hba1c_support.tsv', sep='\t')
    summary = {
        'status': 'completed', 'plan_sha256': PLAN_SHA256,
        'first_association_execution': first, 'last_execution_utc': datetime.now(timezone.utc).isoformat(),
        'primary': rec, 'models': records, 'diagnostics': diagnostics,
        'source_and_eligibility_counts': counts, 'stopped_models': stopped,
        'inference': 'Primary and fixed OLS use HC3 Student-t; Huber uses H1 normal. Root applies two-primary Holm and two-secondary BH only after both analyses finish.',
        'interpretation_limits': [
            'Conditional between-donor observational association, not mediation or a measured fusion-efficiency mechanism.',
            '519 cells reconstruct 65 donor means; cells are not independent inferential units.',
            '24 donors have one cell and5 have two; severe glycaemia and reportedT2D support are limited.',
            'Both densities share pF normalization; absolute-unit same-cell sensitivity addresses a possible denominator artifact.',
            'Public author processing yields nonnegative exocytosis and positive calcium magnitudes; differences from RNA-linked raw data have no established curation explanation.',
            'Same HumanIslets functional resource as r4; not another independent AA-validation cohort.',
            'No additional early/late or glucose-condition discovery models were introduced.'],
        'models_fitted': len([r for r in records if r['status'] == 'fitted']),
    }
    write_json(OUT / 'summary.json', summary)
    print(pd.DataFrame(records)[['model_id', 'n', 'beta', 'ci_low', 'ci_high', 'p']].to_string(index=False))
    print(json.dumps({'status': 'completed', 'primary': rec, 'diagnostics': diagnostics}, indent=2))


if __name__ == '__main__':
    run()
