"""Prespecified donor-level HumanIslets external functional check.

Original CSV files remain read-only. This is an orthogonal exocytosis endpoint,
not AA-stimulated glucagon release. See the dated Analysis_plan.txt for scope.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import sys
import importlib.metadata
from datetime import datetime, timezone
import warnings

import numpy as np
import pandas as pd
import scipy.stats as st
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

CONVERSION = 10.929 / 10
OUTCOME = 'total_exocytosis_fF_pF_donor'
SEED = 20261124


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_csv(path):
    return pd.read_csv(path, keep_default_na=False, na_values=['NA', ''])


def clean_json(x):
    if isinstance(x, dict):
        return {str(k): clean_json(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean_json(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return float(x) if np.isfinite(x) else None
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return x


def write_json(path, x):
    path.write_text(json.dumps(clean_json(x), indent=2, allow_nan=False), encoding='utf-8')


def design(d):
    return pd.DataFrame({'intercept': 1., 'hba1c_per10mmol': d.hba1c * CONVERSION,
                         'age_years': d.donorage, 'male': (d.donorsex == 'Male').astype(float),
                         'bmi': d.bodymassindex}, index=d.index).astype(float)


def eligible(d):
    finite = np.isfinite(d[[OUTCOME, 'hba1c', 'donorage', 'bodymassindex']].astype(float)).all(axis=1)
    return d[finite & (d.donorage >= 18) & (d.diagnosis != 'Type1') &
             d.donorsex.isin(['Female', 'Male'])].copy()


def extract_model(fit, name, term='hba1c_per10mmol', unit='fF/pF per 10 mmol/mol HbA1c',
                  n_donors=None, outcome_sd=None):
    names = fit.model.exog_names
    ix = names.index(term)
    beta = float(np.asarray(fit.params)[ix]); se = float(np.asarray(fit.bse)[ix])
    ci = np.asarray(fit.conf_int())[ix]
    return dict(analysis=name, term=term, n_rows=int(fit.nobs),
                n_donors=int(fit.nobs) if n_donors is None else int(n_donors),
                beta=beta, se=se, ci_low=float(ci[0]), ci_high=float(ci[1]),
                p=float(np.asarray(fit.pvalues)[ix]), units=unit,
                beta_outcome_SD=beta / outcome_sd if outcome_sd else None,
                ci_low_outcome_SD=float(ci[0]) / outcome_sd if outcome_sd else None,
                ci_high_outcome_SD=float(ci[1]) / outcome_sd if outcome_sd else None,
                r_squared=float(fit.rsquared) if hasattr(fit, 'rsquared') else None,
                reference='t with donor-based df' if fit.use_t else 'normal',
                inference_df=float(getattr(fit, 'df_resid_inference', fit.df_resid)) if fit.use_t else None,
                covariance=str(fit.cov_type) if hasattr(fit, 'cov_type') else 'RLM H1')


def fit_hc3(d, name, transform=None):
    y = d[OUTCOME] if transform is None else transform(d[OUTCOME])
    fit = sm.OLS(y.astype(float), design(d)).fit(cov_type='HC3', use_t=False)
    row = extract_model(fit, name,
                        unit='fF/pF per 10 mmol/mol HbA1c' if transform is None else
                        'log(1 + fF/pF) per 10 mmol/mol HbA1c',
                        outcome_sd=float(y.std(ddof=1)))
    return fit, row


def independent_numpy_primary(donor_file, ephys_file):
    """Independent standard-library keyed join followed by explicit OLS/HC3 algebra."""
    clinical = {}
    with donor_file.open(encoding='utf-8-sig', newline='') as f:
        for r in csv.DictReader(f):
            assert r['record_id'] not in clinical
            clinical[r['record_id']] = r
    ids, xx, yy = [], [], []
    with ephys_file.open(encoding='utf-8-sig', newline='') as f:
        for r in csv.DictReader(f):
            if r['cell_type'] != 'Alpha':
                continue
            try:
                if float(r['glucose_mM']) != 5:
                    continue
                c = clinical[r['record_id']]
                y, hb, age, bmi = map(float, [r[OUTCOME], c['hba1c'], c['donorage'], c['bodymassindex']])
            except (ValueError, KeyError):
                continue
            if not all(np.isfinite(v) for v in [y, hb, age, bmi]):
                continue
            if age < 18 or c['diagnosis'] == 'Type1' or c['donorsex'] not in ['Male', 'Female']:
                continue
            ids.append(r['record_id']); yy.append(y)
            xx.append([1, hb * CONVERSION, age, int(c['donorsex'] == 'Male'), bmi])
    X = np.asarray(xx, dtype=float); y = np.asarray(yy)
    assert np.linalg.matrix_rank(X) == X.shape[1]
    inv = np.linalg.inv(X.T @ X)
    beta = inv @ X.T @ y
    res = y - X @ beta
    leverage = np.einsum('ij,jk,ik->i', X, inv, X)
    weights = (res / (1 - leverage))**2
    cov = inv @ ((X.T * weights) @ X) @ inv
    return dict(ids=sorted(ids), beta=float(beta[1]), se=float(np.sqrt(cov[1, 1])),
                n=len(ids), design_rank=int(np.linalg.matrix_rank(X)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--source-root', required=True)
    ap.add_argument('--output-dir', required=True)
    ap.add_argument('--plan-file', default=str(Path(__file__).resolve().parents[1] /
                    'plans' / 'Analysis_plan.txt'))
    a = ap.parse_args()
    R = Path(a.source_root).resolve(); O = Path(a.output_dir).resolve()
    P = R / 'Public_data_search_2026-11-23' / 'portals'
    if O == P or P in O.parents:
        raise SystemExit('Output must not be in the original source-data folder')
    O.mkdir(parents=True, exist_ok=True)
    plan = Path(a.plan_file).resolve()
    lock = plan.with_name('Analysis_plan_lock.json')
    lock_data = json.loads(lock.read_text(encoding='utf-8-sig'))
    assert sha(plan).lower() == lock_data['SHA256'].lower(), 'Locked analysis plan changed'
    files = [P / 'table_donor.csv', P / 'table_ephys_donor.csv', R / 'data_derived' / 'donors.tsv']
    before = {str(p.relative_to(R)): sha(p) for p in files}
    d = read_csv(files[0]); e = read_csv(files[1])
    assert d.record_id.is_unique
    assert not e.duplicated(['record_id', 'cell_type', 'glucose_mM']).any()
    assert e.record_id.isin(d.record_id).all()
    all_e = e.merge(d, on='record_id', how='left', validate='many_to_one')
    alpha = all_e[all_e.cell_type == 'Alpha'].copy()
    flow = []
    def add_flow(label, data):
        flow.append(dict(stage=label, rows=len(data), unique_donors=data.record_id.nunique()))
    add_flow('all clinical donors', d)
    add_flow('all alpha cell condition rows', alpha)
    current = alpha[alpha.glucose_mM == 5].copy(); add_flow('alpha at 5 mM glucose', current)
    current = current[current.donorage >= 18].copy(); add_flow('adult age at least 18 years', current)
    current = current[current.diagnosis != 'Type1'].copy(); add_flow('exclude reported T1D', current)
    current = current[np.isfinite(current[OUTCOME].astype(float))].copy(); add_flow('finite total exocytosis', current)
    current = current[np.isfinite(current.hba1c.astype(float))].copy(); add_flow('finite HbA1c', current)
    primary = eligible(current).sort_values('record_id').reset_index(drop=True)
    add_flow('complete age sex BMI', primary)
    assert len(primary) == 77 and primary.record_id.is_unique
    assert primary.diagnosis.value_counts().to_dict() == {'None': 65, 'Type2': 12}
    pd.DataFrame(flow).to_csv(O / 'cohort_flow.tsv', sep='\t', index=False)
    primary.to_csv(O / 'primary_donor_data.csv', index=False)
    eligibility = alpha[alpha.glucose_mM == 5][['record_id', 'rrid', 'diagnosis', 'donorage', 'donorsex', 'bodymassindex', 'hba1c', OUTCOME]].copy()
    eligibility['in_primary'] = eligibility.record_id.isin(primary.record_id)
    eligibility.to_csv(O / 'primary_eligibility.csv', index=False)


    primary_fit, main_row = fit_hc3(primary, 'Primary alpha total exocytosis at 5 mM')
    rows = [main_row]
    full_terms = pd.DataFrame({'term': primary_fit.model.exog_names,
                              'beta': primary_fit.params, 'HC3_SE': primary_fit.bse,
                              'p': primary_fit.pvalues,
                              'ci_low': primary_fit.conf_int()[0], 'ci_high': primary_fit.conf_int()[1]})
    full_terms.to_csv(O / 'primary_model_terms.tsv', sep='\t', index=False)
    preliminary = dict(primary=main_row, outcome_SD=float(primary[OUTCOME].std(ddof=1)),
                       outcome_min=float(primary[OUTCOME].min()), outcome_max=float(primary[OUTCOME].max()),
                       outcome_median=float(primary[OUTCOME].median()),
                       outcome_q25=float(primary[OUTCOME].quantile(.25)),
                       outcome_q75=float(primary[OUTCOME].quantile(.75)),
                       outcome_zero_n=int((primary[OUTCOME] == 0).sum()),
                       outcome_skewness=float(primary[OUTCOME].skew()),
                       hba1c_min=float(primary.hba1c.min()), hba1c_max=float(primary.hba1c.max()),
                       groups=primary.diagnosis.value_counts().to_dict())
    write_json(O / 'primary_result.json', preliminary)
    print('PRIMARY_RESULT', json.dumps(clean_json(preliminary)), flush=True)


    rlm = sm.RLM(primary[OUTCOME], design(primary), M=sm.robust.norms.HuberT()).fit()
    huber = dict(analysis='Huber robust sensitivity', beta=float(rlm.params['hba1c_per10mmol']),
                 se=float(rlm.bse['hba1c_per10mmol']),
                 ci_low=float(rlm.conf_int().loc['hba1c_per10mmol', 0]),
                 ci_high=float(rlm.conf_int().loc['hba1c_per10mmol', 1]),
                 p=float(rlm.pvalues['hba1c_per10mmol']), n_donors=len(primary),
                 units='fF/pF per 10 mmol/mol HbA1c', covariance='RLM H1', reference='normal',
                 beta_outcome_SD=float(rlm.params['hba1c_per10mmol'] / primary[OUTCOME].std(ddof=1)))
    rows.append(huber)
    log_row = None
    if (primary[OUTCOME] >= 0).all():
        _, log_row = fit_hc3(primary, 'log1p outcome sensitivity', np.log1p)
        rows.append(log_row)
    loo = []
    for i, donor in enumerate(primary.record_id):
        _, rr = fit_hc3(primary.drop(index=i), 'leave one out')
        loo.append(dict(omitted_donor=donor, beta=rr['beta'], se=rr['se'], p=rr['p']))
    pd.DataFrame(loo).to_csv(O / 'leave_one_donor_out.tsv', sep='\t', index=False)
    X = design(primary).to_numpy(); y = primary[OUTCOME].to_numpy(); rng = np.random.default_rng(SEED)
    boot = []
    for i in range(5000):
        ids = rng.integers(0, len(primary), len(primary)); xx, yy = X[ids], y[ids]
        if np.linalg.matrix_rank(xx) != xx.shape[1]:
            boot.append(dict(draw=i, beta=np.nan, status='rank deficient')); continue
        beta = np.linalg.lstsq(xx, yy, rcond=None)[0][1]
        boot.append(dict(draw=i, beta=float(beta), status='ok'))
    boot = pd.DataFrame(boot); boot.to_csv(O / 'primary_donor_bootstrap.tsv', sep='\t', index=False)
    v = boot.beta.dropna().to_numpy()
    boot_summary = dict(draws=len(boot), valid=len(v), seed=SEED, ci_low=float(np.quantile(v, .025)),
                        ci_high=float(np.quantile(v, .975)), median=float(np.median(v)))
    influence = primary_fit.get_influence()
    ii = pd.DataFrame({'record_id': primary.record_id, 'leverage': influence.hat_matrix_diag,
                       'cooks_distance': influence.cooks_distance[0],
                       'externally_studentized_residual': influence.resid_studentized_external})
    ii.to_csv(O / 'primary_influence.tsv', sep='\t', index=False)

    secondary = []
    for g in [1, 10]:
        subset = eligible(alpha[alpha.glucose_mM == g]).sort_values('record_id')
        if len(subset) >= 15:
            _, rr = fit_hc3(subset, f'Alpha total exocytosis at {g} mM')
        else:
            rr = dict(analysis=f'Alpha at {g} mM unavailable', p=1., n_donors=len(subset), beta=np.nan)
        rr['test_id'] = f'alpha_{g}mM'; secondary.append(rr)
    pooled = eligible(alpha).sort_values(['record_id', 'glucose_mM']).reset_index(drop=True)
    pooled.to_csv(O / 'all_alpha_eligible_condition_rows.csv', index=False)
    px = design(pooled)
    px['glucose_1mM'] = (pooled.glucose_mM == 1).astype(float)
    px['glucose_10mM'] = (pooled.glucose_mM == 10).astype(float)
    pf = sm.OLS(pooled[OUTCOME], px).fit(cov_type='cluster', cov_kwds={
        'groups': pooled.record_id, 'use_correction': True, 'df_correction': True}, use_t=True)
    rr = extract_model(pf, 'Alpha all conditions, common slope', n_donors=pooled.record_id.nunique())
    rr['test_id'] = 'alpha_pooled'; secondary.append(rr)

    beta = eligible(all_e[(all_e.cell_type == 'Beta') & (all_e.glucose_mM == 5)])
    common = set(primary.record_id) & set(beta.record_id)
    matched_a = primary[primary.record_id.isin(common)].copy()
    matched_b = beta[beta.record_id.isin(common)].copy()
    matched = pd.concat([matched_a, matched_b], ignore_index=True).sort_values(['record_id', 'cell_type']).reset_index(drop=True)
    matched.to_csv(O / 'matched_alpha_beta_5mM.csv', index=False)
    assert matched.groupby('record_id').size().eq(2).all()
    mx = design(matched)
    mx['alpha'] = (matched.cell_type == 'Alpha').astype(float)
    for c in ['hba1c_per10mmol', 'age_years', 'male', 'bmi']:
        mx[c + '_by_alpha'] = mx[c] * mx.alpha
    mf = sm.OLS(matched[OUTCOME], mx).fit(cov_type='cluster', cov_kwds={
        'groups': matched.record_id, 'use_correction': True, 'df_correction': True}, use_t=True)
    rr = extract_model(mf, 'Matched alpha versus beta HbA1c interaction',
                       term='hba1c_per10mmol_by_alpha', n_donors=len(common))
    rr['test_id'] = 'alpha_beta_interaction'; secondary.append(rr)
    q = multipletests([r['p'] for r in secondary], method='fdr_bh')[1]
    for r, qv in zip(secondary, q):
        r['q_BH_fixed_four'] = float(qv)
    matched_slopes = []
    for cell, subset in [('Alpha', matched_a), ('Beta', matched_b)]:
        _, rr = fit_hc3(subset, 'Matched ' + cell + ' descriptive slope')
        matched_slopes.append(rr)

    pd.DataFrame(rows).to_csv(O / 'primary_and_sensitivity_models.tsv', sep='\t', index=False)
    pd.DataFrame(secondary).to_csv(O / 'secondary_models.tsv', sep='\t', index=False)
    pd.DataFrame(matched_slopes).to_csv(O / 'matched_cell_type_slopes.tsv', sep='\t', index=False)
    descriptions = []
    for group, sub in [('All', primary), ('No diabetes', primary[primary.diagnosis == 'None']),
                       ('T2D', primary[primary.diagnosis == 'Type2'])]:
        for col in ['hba1c', 'donorage', 'bodymassindex', OUTCOME]:
            x = sub[col].astype(float)
            descriptions.append(dict(group=group, variable=col, n=len(x), mean=x.mean(),
                                     sd=x.std(ddof=1), median=x.median(), minimum=x.min(), maximum=x.max()))
    pd.DataFrame(descriptions).to_csv(O / 'primary_characteristics.tsv', sep='\t', index=False)


    independent = independent_numpy_primary(files[0], files[1])
    raw_percent_design = design(primary).copy()
    raw_percent_design['hba1c_per10mmol'] = primary.hba1c
    raw_percent_fit = sm.OLS(primary[OUTCOME], raw_percent_design).fit(cov_type='HC3', use_t=False)
    converted_raw_percent_beta = float(raw_percent_fit.params['hba1c_per10mmol'] * 10 / 10.929)
    local = pd.read_csv(files[2], sep='\t', keep_default_na=False)
    normalize = lambda s: str(s).strip().removeprefix('RRID:').strip()
    primary_rrids = set(primary.rrid.map(normalize))
    local_rrids = set(local.rrid.map(normalize))
    overlap = sorted(primary_rrids & local_rrids)
    all_portal_overlap = sorted(set(d.rrid.dropna().map(normalize)) & local_rrids)
    checks = [
        dict(check='Primary n77 unique donor IDs', passed=len(primary) == 77 and primary.record_id.is_unique),
        dict(check='Primary reported groups 65 ND / 12 T2D', passed=primary.diagnosis.value_counts().to_dict() == {'None': 65, 'Type2': 12}),
        dict(check='Independent raw CSV join gives identical primary IDs', passed=independent['ids'] == sorted(primary.record_id)),
        dict(check='Independent NumPy OLS HbA1c beta matches', passed=abs(independent['beta'] - main_row['beta']) < 1e-9),
        dict(check='Independent NumPy HC3 HbA1c SE matches', passed=abs(independent['se'] - main_row['se']) < 1e-9),
        dict(check='HbA1c percent coefficient times10/10.929 matches reported per10mmol/mol slope', passed=abs(converted_raw_percent_beta-main_row['beta']) < 1e-9),
        dict(check='All primary RRIDs available and unique', passed=primary.rrid.notna().all() and primary.rrid.is_unique),
        dict(check='No primary/project RRID overlap detected', passed=not overlap),
        dict(check='No all-portal/project RRID overlap detected', passed=not all_portal_overlap),
        dict(check='Primary design full rank', passed=np.linalg.matrix_rank(X) == X.shape[1]),
        dict(check='Bootstrap all 5000 fits full rank', passed=len(v) == 5000),
        dict(check='Fixed secondary family has four tests', passed=len(secondary) == 4),
        dict(check='All eligible repeated Alpha rows have 82 donors and142 rows', passed=pooled.record_id.nunique() == 82 and len(pooled) == 142),
        dict(check='Matched alpha/beta has two rows per donor', passed=matched.groupby('record_id').size().eq(2).all()),
        dict(check='Locked plan content unchanged', passed=sha(plan).lower() == lock_data['SHA256'].lower()),
        dict(check='All original source file hashes unchanged', passed=before == {str(p.relative_to(R)): sha(p) for p in files})
    ]
    write_json(O / 'verification_results.json', dict(passed=sum(c['passed'] for c in checks), total=len(checks),
                                                   checks=checks, independent_primary=independent))
    sources = [dict(path=str(p.relative_to(R)), bytes=p.stat().st_size, sha256=before[str(p.relative_to(R))]) for p in files]
    write_json(O / 'source_manifest.json', dict(retrieved_public_data='2026-11-23',
        primary_resource='https://www.humanislets.com/', publication='https://doi.org/10.1016/j.cmet.2024.09.001',
        archived_download_manifest=str((P / 'humanislets_tables_manifest.json').relative_to(R)),
        sources=sources, plan_sha256=sha(plan), plan_lock=lock_data,
        executed_utc=datetime.now(timezone.utc).isoformat(), code_sha256=sha(Path(__file__))))
    results = dict(primary=main_row, primary_distribution=preliminary, primary_sensitivities=rows[1:],
                   bootstrap=boot_summary, leave_one_out=dict(min_beta=min(r['beta'] for r in loo),
                       max_beta=max(r['beta'] for r in loo), all_negative=all(r['beta'] < 0 for r in loo)),
                   secondary=secondary, matched_cell_type_slopes=matched_slopes,
                   overlap=dict(primary_project_rrids=overlap, all_portal_project_rrids=all_portal_overlap,
                       interpretation='No identifier overlap detected; independence across IsletCore publications not certified'),
                   biological_scope='Depolarization-evoked alpha-cell exocytosis, not AA-stimulated glucagon release',
                   plan_status='Locked before outcome associations were fitted',
                   multiplicity='One primary test; four BH-adjusted secondary tests; robustness analyses declared separately',
                   software=dict(python=sys.version, packages={name: importlib.metadata.version(name)
                       for name in ['numpy', 'pandas', 'scipy', 'statsmodels', 'matplotlib']}))
    write_json(O / 'results.json', results)


    plt.rcParams.update({'font.size': 10, 'svg.fonttype': 'none'})
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.5), gridspec_kw={'width_ratios': [1, 1.05]})
    colors = {'None': '#247BA0', 'Type2': '#BB5B37'}
    for group, label in [('None', 'No reported diabetes'), ('Type2', 'Reported T2D')]:
        ss = primary[primary.diagnosis == group]
        ax[0].scatter((ss.hba1c - 2.15) * 10.929, ss[OUTCOME], color=colors[group],
                      alpha=.8, s=32, label=f'{label} (n={len(ss)})')
    ax[0].set(xlabel='HbA1c (mmol/mol)', ylabel='Total alpha-cell exocytosis (fF/pF)', title='A  External donor measurements')
    ax[0].legend(frameon=False, fontsize=8)
    native_sens = [main_row, huber, secondary[0], secondary[1], secondary[2]]
    labels = ['Primary: 5 mM (77 donors)', 'Huber: 5 mM',
              f'1 mM ({secondary[0]["n_donors"]} donors)', f'10 mM ({secondary[1]["n_donors"]} donors)',
              f'All conditions ({secondary[2]["n_donors"]} donors)']
    for i, rr in enumerate(native_sens):
        ax[1].errorbar(rr['beta'], i, xerr=[[rr['beta'] - rr['ci_low']], [rr['ci_high'] - rr['beta']]],
                       fmt='o', color='#247BA0', capsize=2)
    ax[1].set_yticks(range(len(labels)), labels=labels); ax[1].invert_yaxis(); ax[1].axvline(0, color='.5', lw=1)
    ax[1].set(xlabel='Adjusted slope per 10 mmol/mol HbA1c (fF/pF)', title='B  Native-scale estimates')
    for aa in ax:
        aa.spines[['top', 'right']].set_visible(False)
    fig.tight_layout(w_pad=3)
    fig.savefig(O / 'HumanIslets_alpha_exocytosis.png', dpi=240, bbox_inches='tight')
    fig.savefig(O / 'HumanIslets_alpha_exocytosis.svg', bbox_inches='tight')
    fig.savefig(O / 'HumanIslets_alpha_exocytosis.pdf', bbox_inches='tight')
    plt.close(fig)

    findings = f'''HUMANISLETS RELATED EXTERNAL FUNCTIONAL ANALYSIS
Analysis date 24 November 2026 Asia Shanghai

The analysis plan was locked before examining outcome associations. The archived
production v1 data were read without modifying original files. The primary sample
contains 77 adults, 65 reported without diabetes and 12 reported T2D, at 5 mM glucose.
HbA1c, age, sex and BMI are complete. The endpoint is depolarization-evoked alpha
cell exocytosis in fF/pF, not AA-stimulated glucagon secretion.

PRIMARY RESULT
Adjusted native exocytosis slope per 10 mmol/mol HbA1c:
beta = {main_row['beta']:.6g} fF/pF, HC3 SE = {main_row['se']:.6g},
95% CI [{main_row['ci_low']:.6g}, {main_row['ci_high']:.6g}], p = {main_row['p']:.6g}.
Outcome-SD slope = {main_row['beta_outcome_SD']:.6g} per 10 mmol/mol HbA1c.
The primary result is directionally negative but statistically inconclusive.
HbA1c spans {preliminary['hba1c_min']:.3g}-{preliminary['hba1c_max']:.3g}% in this subset.
The observed outcome range is {preliminary['outcome_min']:.4g} to {preliminary['outcome_max']:.4g} fF/pF.
Median exocytosis is {preliminary['outcome_median']:.4g}, IQR
[{preliminary['outcome_q25']:.4g}, {preliminary['outcome_q75']:.4g}], with {preliminary['outcome_zero_n']} zeros.
Skewness is {preliminary['outcome_skewness']:.4g}; all observed extremes were retained.

PRESPECIFIED SENSITIVITIES
Huber beta = {huber['beta']:.6g}, CI [{huber['ci_low']:.6g}, {huber['ci_high']:.6g}].
The 5000 donor-bootstrap interval is [{boot_summary['ci_low']:.6g}, {boot_summary['ci_high']:.6g}].
Leave-one-donor-out beta range = [{min(r['beta'] for r in loo):.6g}, {max(r['beta'] for r in loo):.6g}].
Native/log1p estimates and all robustness results are in
primary_and_sensitivity_models.tsv. The log1p sensitivity p value is
{format(log_row['p'], '.6g') if log_row else 'not applicable due to negative outcomes'}.
Influence diagnostics are
retained for every donor, without outcome-based exclusions.

SECONDARY FAMILY
Four fixed tests are reported in secondary_models.tsv: Alpha 1 mM, Alpha 10 mM,
pooled Alpha conditions with donor clustering, and HbA1c-by-cell-type interaction
in matched Alpha/Beta 5 mM donors. BH adjustment is applied across these four tests.
At 1 mM: n = {secondary[0]['n_donors']}, beta = {secondary[0]['beta']:.6g},
p = {secondary[0]['p']:.6g}, BH q = {secondary[0]['q_BH_fixed_four']:.6g}.
At 10 mM: n = {secondary[1]['n_donors']}, beta = {secondary[1]['beta']:.6g},
p = {secondary[1]['p']:.6g}, BH q = {secondary[1]['q_BH_fixed_four']:.6g}.
All conditions: {secondary[2]['n_rows']} rows from {secondary[2]['n_donors']} donors,
beta = {secondary[2]['beta']:.6g}, p = {secondary[2]['p']:.6g},
BH q = {secondary[2]['q_BH_fixed_four']:.6g}.
Matched Alpha/Beta: {secondary[3]['n_donors']} donors, interaction
beta = {secondary[3]['beta']:.6g}, p = {secondary[3]['p']:.6g},
BH q = {secondary[3]['q_BH_fixed_four']:.6g}.
These secondary associations do not replace the inconclusive primary test or
establish glucose-condition heterogeneity. No HbA1c-by-glucose interaction was
specified or tested. Matched-cell slopes in matched_cell_type_slopes.tsv are
descriptive comparisons; their difference is tested by the specified interaction.
Repeated-condition rows are not independent biological samples.

INTERPRETATION
This is an exploratory external check of broader alpha-cell secretory machinery.
It cannot establish AA specificity or directly replicate the manuscript AA
challenge. The outcome, preparation and response scale differ from the Penn
AA-glucagon phenotype. Observational adjustment does not establish causality.
Computed diagnosis incorporates glycaemia and was not an adjustment variable.
No project RRID overlap was detected in either the primary subset or full portal
download. This does not certify independence across other IsletCore publications.
Previously published anonymous Hb-exocytosis pairs are not counted as an
additional independent replication or pooled with these donors.

VERIFICATION
An independent standard-library raw CSV join and explicit NumPy OLS/HC3 calculation
match the primary donor IDs, coefficient and SE. Original source hashes and locked
plan hashes remain unchanged. Verification results: {sum(c['passed'] for c in checks)}/{len(checks)} passed.
'''
    (O / 'Findings.txt').write_text(findings, encoding='utf-8')
    assert all(c['passed'] for c in checks), 'One or more independent checks failed'
    print(json.dumps(clean_json(dict(primary=main_row, bootstrap=boot_summary,
                                   secondary=secondary, checks_passed=len(checks))), indent=2), flush=True)


if __name__ == '__main__':
    main()
