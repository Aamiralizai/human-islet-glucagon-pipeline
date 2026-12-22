"""Fixed analysis1: raw IBMX/KCl glucagon output and KCl HbA1c shape.

Uses only portable cached inputs in ../data. No manuscript/source mutation,
downloads, clipping, interpolation, peak selection or legacy GLS estimates.
"""
from datetime import datetime, timezone
from pathlib import Path
import io
import json
import zipfile

import numpy as np
import pandas as pd
import statsmodels.api as sm

from common import (BASE, PER10, SEED, adjusted_curve, fit_hc3,
                    fixed_design_diagnostics, rcs_nonlinear, sha256, write_json)

OUT = BASE/'results/analysis1'
QA = BASE/'qa'
PLAN = BASE/'plans/Analysis_plan.txt'
EXPECTED_PLAN = '75b188dac49e3ed179ec2a8480595d9ff4d6e1b0cbe47337e199a35b298a0ce6'
MEMBER = 'Source Data files/Source Data New Fig.2.xlsx'
TERMS = ['hba1c10', 'age', 'male', 'bmi']
KNOTS = [5.0, 5.5, 7.86]
TIMES = list(range(3, 151, 3))
WINDOWS = {
    'ibmx': list(range(69, 91, 3)),
    'kcl': list(range(120, 145, 3)),
    'ibmx_wash': [54, 57, 60],
    'kcl_wash': [114, 117, 120],
    'high_glucose': list(range(12, 40, 3)),
    'basal': [3, 6, 9],
}
INPUTS = ['data/hpap_perifusion_long.tsv.gz', 'data/hpap_perifusion_runs.tsv',
          'data/hpap_donors.tsv', 'data/hpap_r4_vanderbilt_clinical.tsv',
          'data/HIPP_published_source_data.zip']


def clean_rrid(value):
    return str(value).replace('RRID:', '').strip()


def utc():
    return datetime.now(timezone.utc).isoformat()


def require_finite_mean(wide, times):
    selected = wide.loc[:, times].astype(float)
    if not np.isfinite(selected.to_numpy()).all():
        raise ValueError(f'Incomplete response window {times}; no imputation permitted.')
    return selected.mean(axis=1)


def features_from_curves(metadata, rate, pct, cohort):
    """All fixed windows/transformations without exposure-outcome selection."""
    d = metadata.set_index('donor').copy()
    rate = rate.loc[d.index, TIMES].astype(float)
    pct = pct.loc[d.index, TIMES].astype(float)
    assert rate.index.is_unique and d.index.is_unique
    if not np.isfinite(rate.to_numpy()).all() or not np.isfinite(pct.to_numpy()).all():
        raise ValueError(f'{cohort}: finite full raw curves required by fixed caches.')
    for name, times in WINDOWS.items():
        d['raw_'+name] = require_finite_mean(rate, times)
        d['pct_content_'+name] = require_finite_mean(pct, times)
        d['asinh2_'+name] = require_finite_mean(np.arcsinh(rate/2.0), times)
    d['relative_output_asinh2'] = d.asinh2_ibmx-d.asinh2_kcl
    d['relative_output_native'] = d.raw_ibmx-d.raw_kcl
    d['relative_output_pct_content'] = d.pct_content_ibmx-d.pct_content_kcl
    for scale in [1, 5]:
        a = np.arcsinh(rate/float(scale))
        d[f'relative_output_asinh{scale}'] = require_finite_mean(a, WINDOWS['ibmx'])-require_finite_mean(a, WINDOWS['kcl'])
    d['relative_wash_increments_asinh2'] = ((d.asinh2_ibmx-d.asinh2_ibmx_wash)
                                          -(d.asinh2_kcl-d.asinh2_kcl_wash))
    d['relative_glucose_matched_increments_asinh2'] = ((d.asinh2_ibmx-d.asinh2_high_glucose)
                                                     -(d.asinh2_kcl-d.asinh2_kcl_wash))
    for tag, shift in [('earlier', -3), ('later', 3)]:
        a = np.arcsinh(rate/2.0)
        d[f'relative_output_shift_{tag}_asinh2'] = (
            require_finite_mean(a, [t+shift for t in WINDOWS['ibmx']])
            -require_finite_mean(a, [t+shift for t in WINDOWS['kcl']]))
    d['kcl_reserve_asinh2'] = d.asinh2_kcl-d.asinh2_kcl_wash
    d['hba1c10'] = (d.hba1c-5.7)/PER10
    d['hba1c_rcs'] = rcs_nonlinear(d.hba1c, KNOTS)
    d['cohort'] = cohort
    d['raw_zero_points'] = rate.eq(0).sum(axis=1)
    d['raw_negative_points'] = rate.lt(0).sum(axis=1)
    d['complete_samples'] = rate.notna().sum(axis=1)
    long = rate.rename_axis(index='donor', columns='time_min').stack().rename('rate_pg_per_100IEQ_min').reset_index()
    long['pct_content_per_min'] = pct.stack().to_numpy()
    long['asinh2_rate'] = np.arcsinh(long.rate_pg_per_100IEQ_min/2.0)
    long['cohort'] = cohort
    return d.reset_index(), long


def load_sources():
    manifest = json.loads((BASE/'data/source_manifest.json').read_text(encoding='utf-8'))
    hashes = {}
    by_path = {r['path']: r for r in manifest['files']}
    for name in INPUTS:
        p = BASE/name
        rec = by_path[name]
        actual = sha256(p)
        assert actual == rec['sha256'] and p.stat().st_size == rec['bytes'], name
        hashes[name] = {'sha256': actual, 'bytes': p.stat().st_size}
    clinical = pd.read_csv(BASE/'data/hpap_r4_vanderbilt_clinical.tsv', sep='\t')

    cols = ['donor', 'group', 'hba1c', 'age', 'male', 'bmi', 'isolation_year', 'year_was_imputed']
    hp = clinical.loc[clinical.age.ge(18), cols].sort_values('donor').copy()
    assert len(hp) == 73 and hp.group.value_counts().to_dict() == {'control': 49, 'T2D': 24}
    assert hp.donor.is_unique and hp.male.isin([0.0, 1.0]).all()
    donors = pd.read_csv(BASE/'data/hpap_donors.tsv', sep='\t').set_index('donor')
    assert donors.index.is_unique
    sex = donors.sex.reindex(hp.donor).map({'Male': 1.0, 'Female': 0.0})
    assert sex.notna().all() and np.array_equal(sex.to_numpy(), hp.male.to_numpy())
    hp['sex_source'] = donors.sex.reindex(hp.donor).to_numpy()
    hp['rrid'] = donors.rrid.reindex(hp.donor).map(clean_rrid).to_numpy()
    assert hp.rrid.is_unique
    L = pd.read_csv(BASE/'data/hpap_perifusion_long.tsv.gz', sep='\t')
    L = L[(L.lab=='Vanderbilt') & (L.hormone=='glucagon') & L.donor.isin(hp.donor)].copy()
    assert not L.duplicated(['donor', 'time_min']).any()
    hp_rate = L.pivot(index='donor', columns='time_min', values='value').reindex(hp.donor)
    hp_pct = L.pivot(index='donor', columns='time_min', values='value_pct_content').reindex(hp.donor)
    assert hp_rate.columns.tolist() == TIMES
    with zipfile.ZipFile(BASE/'data/HIPP_published_source_data.zip') as z:
        payload = z.read(MEMBER)
    x = pd.ExcelFile(io.BytesIO(payload))
    C = pd.read_excel(x, sheet_name='N=299_perifusion_GCG_IEQ')
    C.columns = ['time_min']+[clean_rrid(c) for c in C.columns[1:]]
    assert C.time_min.tolist() == TIMES and len(set(C.columns[1:])) == 299
    P = pd.read_excel(x, sheet_name='Processed data')
    P = P.rename(columns={'RRID':'rrid', 'Age (years)':'age', 'Sex':'sex_source',
                          'Donor HbA1c (%)':'hba1c', 'BMI\xa0(kg/m2)':'bmi',
                          'Islet Glucagon Content (pg/IEQ)':'content_pg_per_IEQ'})
    P['rrid'] = P.rrid.map(clean_rrid)
    assert P.rrid.is_unique
    ih = P[P.rrid.isin(C.columns[1:])].copy()
    assert len(ih)==299
    ih['adult'] = ih.age.ge(18)
    ih['clinical_complete'] = ih[['hba1c','age','sex_source','bmi']].notna().all(axis=1)
    ih['male'] = ih.sex_source.map({'Male':1.0, 'Female':0.0})
    assert ih.male.notna().all() and ih.clinical_complete.all()
    eligibility = ih[['rrid','age','sex_source','hba1c','bmi','adult','clinical_complete','content_pg_per_IEQ']].copy()
    eligibility['included'] = eligibility.adult & eligibility.clinical_complete
    eligibility.to_csv(OUT/'hipp_eligibility.tsv', sep='\t', index=False)
    ih = ih[ih.adult & ih.clinical_complete].copy()
    assert len(ih)==295 and ih.hba1c.max()==6.4 and ih.hba1c.min()==4.0
    assert ih.hba1c.ge(5.7).sum()==76 and ih.content_pg_per_IEQ.gt(0).all()
    ih['donor'] = ih.rrid
    ih['group'] = 'reported_without_diabetes'
    ih = ih[['donor','rrid','group','hba1c','age','male','bmi','sex_source','content_pg_per_IEQ']].sort_values('donor')
    raw = C.set_index('time_min').T.astype(float)
    assert raw.index.is_unique

    ih_rate = raw.reindex(ih.donor)
    ih_pct = ih_rate.div(ih.set_index('donor').content_pg_per_IEQ, axis=0)
    assert not set(hp.rrid) & set(ih.rrid)
    hfeatures, hlong = features_from_curves(hp, hp_rate, hp_pct, 'HPAP')
    ifeatures, ilong = features_from_curves(ih, ih_rate, ih_pct, 'HIPP')
    return pd.concat([hfeatures, ifeatures], ignore_index=True), pd.concat([hlong, ilong], ignore_index=True), hashes


def model(features, cohort, outcome, model_id, label, family, target='hba1c10', extra_terms=None, common_range=False):
    d = features[features.cohort.eq(cohort)].copy()
    if common_range:
        d = d[d.hba1c.between(4.5, 6.4)].copy()
    terms = TERMS + (extra_terms or [])
    units = '%content/min' if outcome=='relative_output_pct_content' else ('pg/100IEQ/min' if outcome=='relative_output_native' else 'asinh transformed difference')
    try:
        record, fit, X, y = fit_hc3(d, outcome, terms, label, target=target)
        record.update({'model_id':model_id, 'cohort':cohort, 'family':family, 'status':'ok',
                       'outcome_units':units, 'common_hba1c_range':bool(common_range)})
        coefs = pd.DataFrame({'term':fit.params.index, 'beta':fit.params.to_numpy(),
                              'se':fit.bse.to_numpy(), 'ci_low':fit.conf_int().iloc[:,0].to_numpy(),
                              'ci_high':fit.conf_int().iloc[:,1].to_numpy(), 'p':fit.pvalues.to_numpy()})
        coefs['model_id'] = model_id
        coefs['inference_note'] = 'Coefficient details; inferential families defined only in frozen plan.'
        return record, fit, X, y, d, coefs
    except ValueError as error:
        record = {'model_id':model_id, 'analysis':label, 'cohort':cohort, 'family':family,
                  'outcome':outcome, 'term':target, 'status':'STOP_gate_failed',
                  'reason':str(error), 'n':len(d), 'terms':';'.join(terms), 'outcome_units':units}
        return record, None, None, None, d, pd.DataFrame()


def partial_data(fit, X, y, d):
    Z = X.drop(columns='hba1c10').to_numpy()
    x = X.hba1c10.to_numpy()
    yp = np.asarray(y)-Z@np.linalg.lstsq(Z, np.asarray(y), rcond=None)[0]
    xp = x-Z@np.linalg.lstsq(Z, x, rcond=None)[0]
    return pd.DataFrame({'donor':d.donor.to_numpy(), 'cohort':d.cohort.to_numpy(),
                         'group':d.group.to_numpy(), 'hba1c':d.hba1c.to_numpy(),
                         'hba1c10_residual':xp, 'relative_output_asinh2_residual':yp,
                         'full_model_fitted':fit.fittedvalues.to_numpy(),
                         'full_model_residual':fit.resid.to_numpy()})


def curve_for_model(fit, X, d, nonlinear=False):
    grid = np.linspace(d.hba1c.min(), d.hba1c.max(), 201)
    values = {name:np.full(len(grid), float(d[name].mean())) for name in X.columns if name!='const'}
    values['hba1c10'] = (grid-5.7)/PER10
    if nonlinear:
        values['hba1c_rcs'] = rcs_nonlinear(grid, KNOTS)
    design = pd.DataFrame({'const':np.ones(len(grid)), **values})[list(X.columns)]
    result = adjusted_curve(fit, design, grid)
    result['cohort'] = d.cohort.iloc[0]
    result['adjustment'] = 'age/male/BMI at cohort means; pointwise HC3-t intervals'
    return result


def run():
    OUT.mkdir(parents=True, exist_ok=True); QA.mkdir(parents=True, exist_ok=True)
    if sha256(PLAN)!=EXPECTED_PLAN:
        raise RuntimeError('Frozen analysis plan hash mismatch.')
    features, raw_curves, hashes = load_sources()
    assert len(features)==368 and not features.duplicated(['cohort','donor']).any()
    features.to_csv(OUT/'donor_features.tsv', sep='\t', index=False)
    raw_curves.to_csv(OUT/'raw_time_curves.tsv', sep='\t', index=False)
    first_path = QA/'analysis1_first_execution.json'
    if first_path.exists():
        first = json.loads(first_path.read_text(encoding='utf-8'))
        assert first['plan_sha256']==EXPECTED_PLAN
    else:
        first = {'first_association_utc':utc(), 'plan_sha256':EXPECTED_PLAN,
                 'script_sha256':sha256(Path(__file__)),
                 'meaning':'Recorded immediately before first new analysis1 model; not a public preregistration.'}
        write_json(first_path, first)
    records=[]; coefficients=[]; partials=[]; curves=[]; primary_diag=None
    def add(**kwargs):
        result = model(features, **kwargs)
        records.append(result[0])
        if not result[-1].empty: coefficients.append(result[-1])
        return result
    primary = add(cohort='HPAP', outcome='relative_output_asinh2', model_id='A1_PRIMARY_HPAP',
                  label='PRIMARY: HPAP relative IBMX minus KCl output', family='primary')
    external = add(cohort='HIPP', outcome='relative_output_asinh2', model_id='A1_EXTERNAL_HIPP',
                   label='EXTERNAL: HIPP lower-range relative IBMX minus KCl output', family='external_related')
    for result in [primary, external]:
        rec, fit, X, y, d, _ = result
        if fit is not None: partials.append(partial_data(fit, X, y, d))
    if primary[1] is not None:
        _, fit, X, y, d, _ = primary
        primary_diag, boot, loo, influence = fixed_design_diagnostics(fit, X, y, d.donor, 'hba1c10', draws=5000, seed=SEED)
        boot.to_csv(OUT/'primary_bootstrap.tsv', sep='\t', index=False)
        loo.to_csv(OUT/'primary_leave_one_out.tsv', sep='\t', index=False)
        influence.to_csv(OUT/'primary_influence.tsv', sep='\t', index=False)
    sensitivities = [
        ('NATIVE', 'relative_output_native', 'native-rate IBMX minus KCl'),
        ('ASINH1', 'relative_output_asinh1', 'asinh scale1 IBMX minus KCl'),
        ('ASINH5', 'relative_output_asinh5', 'asinh scale5 IBMX minus KCl'),
        ('CONTENT', 'relative_output_pct_content', 'native percent-content IBMX minus KCl'),
        ('WASH_INCREMENT', 'relative_wash_increments_asinh2', 'asinh2 increments relative preceding washes'),
        ('GLUCOSE_REFERENCE', 'relative_glucose_matched_increments_asinh2', 'asinh2 increments with high-glucose IBMX reference'),
        ('EARLIER', 'relative_output_shift_earlier_asinh2', 'response windows shifted3min earlier'),
        ('LATER', 'relative_output_shift_later_asinh2', 'response windows shifted3min later'),
    ]
    for cohort in ['HPAP', 'HIPP']:
        for tag, outcome, label in sensitivities:
            add(cohort=cohort, outcome=outcome, model_id=f'A1_SENS_{cohort}_{tag}',
                label=f'SENSITIVITY: {cohort} {label}', family='fixed_sensitivity')
        add(cohort=cohort, outcome='relative_output_asinh2', model_id=f'A1_SENS_{cohort}_COMMON_RANGE',
            label=f'SENSITIVITY: {cohort} common HbA1c4.5-6.4%', family='fixed_sensitivity', common_range=True)
    add(cohort='HPAP', outcome='relative_output_asinh2', model_id='A1_SENS_HPAP_ISOLATION_YEAR',
        label='SENSITIVITY: HPAP add frozen isolation year', family='fixed_sensitivity', extra_terms=['isolation_year'])
    nonlinear = add(cohort='HPAP', outcome='kcl_reserve_asinh2', model_id='A1_SECONDARY_KCL_NONLINEAR',
                    label='SECONDARY: HPAP nonlinear KCl reserve', family='secondary',
                    extra_terms=['hba1c_rcs'], target='hba1c_rcs')
    hipp_kcl = add(cohort='HIPP', outcome='kcl_reserve_asinh2', model_id='A1_EXTERNAL_KCL_LINEAR_HIPP',
                   label='EXTERNAL DESCRIPTIVE: HIPP lower-range linear KCl reserve', family='external_descriptive')
    for result, nonlin in [(nonlinear, True), (hipp_kcl, False)]:
        rec, fit, X, y, d, _ = result
        if fit is not None:
            curve = curve_for_model(fit, X, d, nonlinear=nonlin)
            curve['model_id'] = rec['model_id'];curves.append(curve)
    pd.DataFrame(records).to_csv(OUT/'models.tsv', sep='\t', index=False)
    pd.concat(coefficients, ignore_index=True).to_csv(OUT/'coefficients.tsv', sep='\t', index=False)
    pd.concat(partials, ignore_index=True).to_csv(OUT/'primary_partial_residuals.tsv', sep='\t', index=False)
    pd.concat(curves, ignore_index=True).to_csv(OUT/'kcl_adjusted_curves.tsv', sep='\t', index=False)
    density = features[['cohort','donor','group','hba1c','kcl_reserve_asinh2']]
    density.to_csv(OUT/'kcl_curve_observed_support.tsv', sep='\t', index=False)
    summary = {
        'status':'complete' if all(r['status']=='ok' for r in records) else 'complete_with_reported_model_gate_failures',
        'plan_sha256':EXPECTED_PLAN, 'first_association_utc':first['first_association_utc'],
        'last_executed_utc':utc(), 'script_sha256':sha256(Path(__file__)),
        'source_manifest_sha256':sha256(BASE/'data/source_manifest.json'), 'source_inputs':hashes,
        'cohorts':{'HPAP':{'n':73,'controls':49,'reported_T2D':24,'hba1c_range':[4.5,10.8],
                           'hba1c_ge6p5':14,'above_upper_spline_knot':8,
                           'year_was_imputed':int(features.loc[features.cohort.eq('HPAP'),'year_was_imputed'].astype(str).str.lower().eq('true').sum())},
                   'HIPP':{'n':295,'raw_donors':299,'excluded_minors':4,'hba1c_range':[4.0,6.4],'hba1c_ge5p7':76,'hba1c_ge6p5':0}},
        'primary':primary[0], 'external_related':external[0], 'secondary_nonlinear':nonlinear[0],
        'external_kcl_linear':hipp_kcl[0], 'primary_diagnostics':primary_diag,
        'all_models_requested':len(records), 'model_gate_failures':[r for r in records if r['status']!='ok'],
        'fixed_response_windows_minutes':WINDOWS, 'fixed_asinh_scale_pg_per_100IEQ_min':2.0,
        'spline_knots_hba1c_percent':KNOTS,
        'multiplicity':'Root combines the2 primary p-values for Holm sensitivity and2 secondary p-values forBH; no new discovery family created here.',
        'interpretation_limits':['Observational between-donor associations, not causal drugrescue or diseaseprogression.',
            'Published analytical windows differ from administration windows and include wash/outflow dynamics; drugcontext and glucose differ.',
            'HIPP supports only low-Hb range and is not independent AA or diabetic descending-arm validation.',
            'Hypotheses informed by earlier project/workflows57-59 and published studies; local plan is not prospective publicpreregistration.',
            'Exact RRID non-overlap does not rule out undisclosed reuse.'],
        'data_handling':{'raw_zeros_preserved':True,'negative_estimates_preserved_if_present':True,
            'clipping':False,'imputation':False,'peak_selection':False,'legacy_GLS_used':False,
            'outside_BASE_writes':False,'r4_manuscript_or_reference_edits':False},
        'portable_outputs':{'donor_features_sha256':sha256(OUT/'donor_features.tsv'), 'models_sha256':sha256(OUT/'models.tsv')},
    }
    write_json(OUT/'analysis_summary.json', summary)
    print(pd.DataFrame(records)[['model_id','n','beta','ci_low','ci_high','p','status']].to_string(index=False))
    print(json.dumps(primary_diag, indent=2))
    return summary


if __name__=='__main__':
    run()
