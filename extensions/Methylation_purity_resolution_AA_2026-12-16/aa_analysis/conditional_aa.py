"""Gated donor-level AA association. No input is read when imported.

Actual functional fields are selected only after validate_gate() accepts the
root-issued gate. Use --self-test for synthetic-only numerical verification.
"""
import sys
sys.dont_write_bytecode = True
import os, json, hashlib, argparse
from pathlib import Path
from datetime import datetime, timezone
BASE = Path(__file__).resolve().parent
NEW = BASE.parent
PROJECT = NEW.parent
for key in ('TMP', 'TEMP', 'TMPDIR', 'MPLCONFIGDIR', 'PIP_CACHE_DIR'):
    os.environ[key] = str(BASE / 'tmp' / key.lower())
    Path(os.environ[key]).mkdir(parents=True, exist_ok=True)
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import t as student_t

PLAN_SHA = 'e054879409997e628f4596590402d0f07f890b9864f9114a6e265107c41be390'
SPEC_SHA = '1706a0334ea7fdc12b2f9cfbecf6ebac25954d1a61cdbb55782afcdea7a41a19'
PANEL_SHA = '2d3be021e779be7bce5f2972805284f6b0ab550ec23711b949b7e10e026b6e2f'
Y = 'log_aa_minus_kcl'
FUNCTION_FIELDS = ['donor', Y, 'log_aa_increment', 'log_kcl_increment', 'raw_aa_minus_kcl']
MIN_DF = 4
BOOTSTRAP_REPS = 1000
SEED = 20261216
class AcceptedGate(dict):
    """Created only after root gate and input integrity checks pass."""
    pass


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(8 * 1024**2), b''): h.update(block)
    return h.hexdigest()


def validate_gate(gate_path):
    """Only the gate and pinned design files are opened before acceptance."""
    p = Path(gate_path).resolve()
    if p.name != 'MODEL_GATE.json' or not p.is_relative_to(NEW.resolve()):
        raise RuntimeError('Gate must be MODEL_GATE.json within this new phase')
    gate = json.loads(p.read_text(encoding='utf-8'))
    checks = {'schema_version': 'AA_MODEL_GATE_V1',
              'status': 'ACCEPTED_FOR_FROZEN_AA_ASSOCIATION', 'approved_by': '/root',
              'root_authorized': True, 'biological_regions_frozen': True,
              'target_measurement_qc_accepted': True,
              'cohort_frozen_before_outcome_read': True}
    for k, v in checks.items():
        if gate.get(k) != v: raise RuntimeError('Unaccepted model gate: ' + k)
    branch = gate.get('analysis_branch'); scope = gate.get('protocol_scope')
    if branch == 'validated_proxy':
        if not gate.get('purity_validation_accepted') or scope not in ('pooled_validated', 'WGBS_only'):
            raise RuntimeError('Validated-proxy branch scientific gate missing')
    elif branch == 'source13_exploratory':
        if not gate.get('source_preparation_purity_linkage_accepted') or scope != 'source13_assay_adjusted':
            raise RuntimeError('Exact-source fallback gate missing')
        if len(gate.get('cohort_donors', [])) > 13: raise RuntimeError('Source fallback cannot expand past 13')
    else: raise RuntimeError('Unknown frozen analysis branch')
    for name, expected in [('STUDY_PLAN.md', PLAN_SHA), ('MODEL_SPEC.json', SPEC_SHA),
                           ('BIOLOGICAL_PANEL_FREEZE.json', PANEL_SHA)]:
        if sha(NEW / 'aa_design' / name) != expected: raise RuntimeError('Sealed design changed: ' + name)
    donors = gate.get('cohort_donors', [])
    if not donors or len(set(donors)) != len(donors): raise RuntimeError('Frozen cohort must list unique donors')
    for key in ('features', 'exposures', 'clinical'):
        item = gate.get('inputs', {}).get(key, {})
        q = Path(item.get('path', '')).resolve()
        if not q.is_file() or not q.is_relative_to(PROJECT.resolve()): raise RuntimeError('Input must be in X: project')
        if len(item.get('sha256', '')) != 64 or sha(q) != item['sha256']:
            raise RuntimeError('Input hash mismatch: ' + key)
    if 'purity_draws' in gate['inputs']:
        item = gate['inputs']['purity_draws']; q = Path(item['path']).resolve()
        if not q.is_relative_to(NEW.resolve()) or sha(q) != item['sha256']:
            raise RuntimeError('Conditional-purity draw hash mismatch')
    return AcceptedGate(gate)


def load_accepted_data(gate):
    """Called only by run() after the gate; parse only fixed functional fields."""
    if not isinstance(gate, AcceptedGate): raise RuntimeError('Input parsing requires the validated root gate')
    inputs = gate['inputs']
    features = pd.read_csv(inputs['features']['path'], sep='\t', usecols=FUNCTION_FIELDS)
    clinical = pd.read_csv(inputs['clinical']['path'], sep='\t')
    exposure = pd.read_csv(inputs['exposures']['path'], sep='\t')
    required = ['donor', 'S', 'E_alpha', 'E_beta', 'alpha_mixture_fraction', 'beta_mixture_fraction', 'assay']
    if not set(required).issubset(exposure): raise RuntimeError('Exposure interface missing required columns')
    for frame in (features, clinical, exposure):
        if frame.donor.duplicated().any(): raise RuntimeError('Donor duplicated in input')
    wanted = gate['cohort_donors']
    for frame in (features, clinical, exposure):
        if not set(wanted).issubset(frame.donor): raise RuntimeError('Frozen donor absent from input')
    clinical = clinical[clinical.donor.isin(wanted)].copy()
    if 'T2D' not in clinical:
        mapping = {'T2D': 1, 'CTL': 0, 'CONTROL': 0, 'ND': 0, 'NONDIABETIC': 0, 'NON-DIABETIC': 0}
        clinical['T2D'] = clinical.group.astype(str).str.upper().map(mapping)
        if clinical.T2D.isna().any(): raise RuntimeError('Unrecognized clinical disease label')
    if 'male' not in clinical:
        clinical['male'] = clinical.sex.astype(str).str.upper().map({'MALE': 1, 'M': 1, 'FEMALE': 0, 'F': 0})

    cols = ['donor', 'age', 'T2D', 'hba1c', 'bmi', 'male', 'isolation_year', 'alpha_frac_hist']
    optional = [k for k in ['C_full_composition', 'source_alpha_purity', 'source_beta_purity'] if k in exposure]
    d = clinical[cols].merge(exposure[required+optional], on='donor', validate='one_to_one')
    d = d.merge(features, on='donor', validate='one_to_one').set_index('donor').loc[wanted].reset_index()
    if not set(d.assay).issubset({'WGBS', 'EM-Seq'}): raise RuntimeError('Unknown assay')
    if gate['protocol_scope'] == 'WGBS_only' and not d.assay.eq('WGBS').all():
        raise RuntimeError('Frozen WGBS branch contains another protocol')
    for col in ['alpha_mixture_fraction', 'beta_mixture_fraction']:
        if not d[col].between(0, 1).all(): raise RuntimeError('Purity fractions must be finite 0–1')
    if not np.allclose(d.S + d.E_alpha + d.E_beta, 1, atol=1e-10, rtol=0):
        raise RuntimeError('Exposure orientation/displacement identity failed')
    if not (pd.to_numeric(d.age, errors='raise') >= 18).all(): raise RuntimeError('Adult cohort required')
    return d


def covariates(gate):
    cov = ['age10']
    if gate['analysis_branch'] == 'validated_proxy': cov += ['T2D', 'alpha_mixture_fraction', 'beta_mixture_fraction']
    if gate['protocol_scope'] != 'WGBS_only': cov += ['EMSeq']
    return cov


def scaled(d):
    d = d.copy()
    d['S_point1'] = d.S / .1
    d['Ealpha_point1'] = d.E_alpha / .1
    d['Ebeta_point1'] = d.E_beta / .1
    d['age10'] = (d.age - 50) / 10
    d['EMSeq'] = d.assay.eq('EM-Seq').astype(float)
    d['bmi5'] = (d.bmi - 25) / 5
    d['hba1c_centered'] = d.hba1c - 5.5
    d['isolation_year_centered'] = d.isolation_year - 2019
    return d


def fit(d, outcome, predictors, effect='S_point1', contrast=None):
    """No model selection. All failure states remain in output."""
    columns = [outcome] + predictors
    z = d[columns].apply(pd.to_numeric, errors='raise')
    if np.isinf(z.to_numpy()).any(): raise RuntimeError('Infinity is invalid in model input')
    z = z.dropna(); n = len(z)
    result = {'outcome': outcome, 'predictors': '|'.join(predictors), 'effect': effect,
              'n_donors': n, 'n_missing': len(d)-n, 'df_resid': n-len(predictors)-1,
              'status': 'NOT_ESTIMABLE', 'beta': np.nan, 'ci_low': np.nan,
              'ci_high': np.nan, 'p': np.nan, 'se_HC3': np.nan,
              'conditioning_warning': False}
    x = np.column_stack([np.ones(n), z[predictors].to_numpy(float)])
    if n == 0: result['reason'] = 'no_complete_cases'; return result, None
    rank = int(np.linalg.matrix_rank(x)); result['rank'] = rank
    if rank != x.shape[1] or result['df_resid'] < MIN_DF:
        result['reason'] = 'rank_deficient_or_df_less_than_4'; return result, None
    if float(z[outcome].std(ddof=0)) <= np.finfo(float).eps:
        result['reason'] = 'no_outcome_variation'; return result, None
    normalized = (x[:, 1:] - x[:, 1:].mean(0)) / x[:, 1:].std(0, ddof=0)
    condition = float(np.linalg.cond(np.column_stack([np.ones(n), normalized])))
    result['standardized_condition_number'] = condition
    result['conditioning_warning'] = condition > 30
    if not np.isfinite(condition) or condition > 1e8:
        result['reason'] = 'numerically_unstable_condition_number'; return result, None
    leverage = (np.linalg.qr(x, mode='reduced')[0]**2).sum(axis=1)
    result['maximum_leverage'] = float(leverage.max())
    if (leverage >= 1-1e-10).any():
        result['reason'] = 'unit_leverage_HC3_undefined'; return result, None
    model = sm.OLS(z[outcome].to_numpy(float), x).fit(cov_type='HC3', use_t=True)
    if contrast is None:
        c = np.zeros(x.shape[1]); c[1+predictors.index(effect)] = 1
    else:
        c = np.array([contrast.get('intercept', 0)] + [contrast.get(k, 0) for k in predictors], float)
    test = model.t_test(c, use_t=True)
    low, high = np.asarray(test.conf_int(alpha=.05)).ravel()
    statistics = [np.asarray(test.effect).item(), np.asarray(test.sd).item(), low, high,
                  np.asarray(test.pvalue).item(), np.asarray(test.tvalue).item()]
    if not np.isfinite(statistics).all():
        result['reason'] = 'nonfinite_HC3_inference'; return result, None
    result.update(status='ESTIMATED', beta=float(np.asarray(test.effect).item()),
                  se_HC3=float(np.asarray(test.sd).item()),
                  ci_low=float(low), ci_high=float(high), p=float(np.asarray(test.pvalue).item()),
                  df_resid=float(model.df_resid), t=float(np.asarray(test.tvalue).item()))
    return result, model


def bh_fixed_five(rows):
    assert len(rows) == 5
    p = np.array([r['p'] for r in rows], float)
    finite = np.isfinite(p); work = np.where(finite, p, 1.)
    order = np.argsort(work, kind='stable')
    adjusted = np.minimum.accumulate((work[order]*5/np.arange(1,6))[::-1])[::-1].clip(0,1)
    q = np.empty(5); q[order] = adjusted
    for i, row in enumerate(rows): row['q_BH_fixed_family5'] = float(q[i]) if finite[i] else np.nan
    return rows


def all_fixed_models(d, gate):
    cov = covariates(gate); rows = []
    def add(name, outcome, predictors, frame=d, effect='S_point1', contrast=None):
        row, _ = fit(frame, outcome, predictors, effect, contrast)
        row['analysis'] = name; rows.append(row); return row
    add('PRIMARY', Y, ['S_point1']+cov)

    secondary = []
    for name, outcome in [('secondary_AA', 'log_aa_increment'), ('secondary_KCl', 'log_kcl_increment')]:
        secondary.append(add(name, outcome, ['S_point1']+cov))
    joint = ['Ealpha_point1', 'Ebeta_point1']+cov
    secondary.append(add('secondary_Ealpha_joint', Y, joint, effect='Ealpha_point1'))
    secondary.append(add('secondary_Ebeta_joint', Y, joint, effect='Ebeta_point1'))
    secondary.append(add('secondary_Ealpha_minus_Ebeta', Y, joint, effect='Ealpha_minus_Ebeta',
                         contrast={'Ealpha_point1': 1, 'Ebeta_point1': -1}))
    bh_fixed_five(secondary)
    add('sensitivity_raw_increment_difference', 'raw_aa_minus_kcl', ['S_point1']+cov)
    if gate['analysis_branch'] == 'source13_exploratory':
        add('sensitivity_add_T2D', Y, ['S_point1']+cov+['T2D'])
        add('sensitivity_add_both_source_purities', Y, ['S_point1']+cov+['alpha_mixture_fraction','beta_mixture_fraction'])
        hcov = cov+['hba1c_centered']
    else: hcov = ['hba1c_centered' if k=='T2D' else k for k in cov]
    add('sensitivity_HbA1c_replaces_disease_term', Y, ['S_point1']+hcov)
    add('sensitivity_add_BMI_and_sex', Y, ['S_point1']+cov+['bmi5', 'male'])
    add('sensitivity_add_isolation_year', Y, ['S_point1']+cov+['isolation_year_centered'])
    add('sensitivity_add_histology_alpha_only', Y, ['S_point1']+cov+['alpha_frac_hist'])
    if 'C_full_composition' in d:
        add('sensitivity_add_full7class_projection', Y, ['S_point1']+cov+['C_full_composition'])
    else:
        rows.append({'analysis':'sensitivity_add_full7class_projection','status':'UNAVAILABLE_REFERENCE_COMPOSITION_NOT_SUPPLIED'})
    if gate['analysis_branch']=='validated_proxy':
        sourcecols = ['source_alpha_purity', 'source_beta_purity']
        if set(sourcecols).issubset(d):
            sub=d.dropna(subset=sourcecols).copy()
            if len(sub)>13: raise RuntimeError('Exact-source sensitivity cannot expand past frozen 13')
            sub['alpha_mixture_fraction']=sub.source_alpha_purity
            sub['beta_mixture_fraction']=sub.source_beta_purity
            add('sensitivity_exact_source13_with_source_purities',Y,['S_point1']+cov,frame=sub)
        else: rows.append({'analysis':'sensitivity_exact_source13_with_source_purities','status':'UNAVAILABLE_SOURCE_ESTIMATES_NOT_SUPPLIED'})
    return rows


def donor_robustness(d, gate):
    cov = covariates(gate); loo=[]; boot=[]; rng=np.random.default_rng(SEED)
    d=d.dropna(subset=[Y,'S_point1']+cov).copy()
    if len(d)==0:return [],[],{'status':'NO_COMPLETE_PRIMARY_DONORS','bootstrap_replicates':0}
    for donor in d.donor:
        row,_=fit(d[d.donor.ne(donor)],Y,['S_point1']+cov)
        row['omitted_donor']=donor;loo.append(row)
    for k in range(BOOTSTRAP_REPS):
        row,_=fit(d.iloc[rng.integers(0,len(d),len(d))],Y,['S_point1']+cov)
        boot.append({'replicate':k,'status':row['status'],'beta':row['beta'],'reason':row.get('reason','')})
    valid=np.array([r['beta'] for r in boot if r['status']=='ESTIMATED'])
    summary={'bootstrap_replicates':BOOTSTRAP_REPS,'estimable_replicates':len(valid),'seed':SEED,
             'scope':'Whole-donor resampling conditional on supplied S and composition; does not propagate reference or purity error',
             'percentile_interval_reportable':len(valid)>=.9*BOOTSTRAP_REPS}
    if summary['percentile_interval_reportable']:
        summary['beta_percentile_2_5'],summary['beta_percentile_97_5']=map(float,np.quantile(valid,[.025,.975]))
    return loo,boot,summary


def conditional_purity_models(d, gate):
    item=gate['inputs'].get('purity_draws')
    if not item:return [],{'status':'NOT_SUPPLIED','scope':'Main HC3/t uncertainty conditions on supplied purity estimates'}
    with np.load(item['path'],allow_pickle=False) as z:
        ids=z['donors'].astype(str).tolist()
        if len(set(ids))!=len(ids) or not set(d.donor).issubset(ids):raise RuntimeError('Purity-draw donor mapping invalid')
        ix=[ids.index(x) for x in d.donor]
        arrays={key:np.array(z[key],float)[:,ix] for key in
                ['alpha_mixture_fraction_draws','beta_mixture_fraction_draws']}
        for key in ['S_draws','E_alpha_draws','E_beta_draws','C_full_composition_draws']:
            if key in z:arrays[key]=np.array(z[key],float)[:,ix]
    for key,value in arrays.items():
        if value.shape!=(500,len(d)) or not np.isfinite(value).all():raise RuntimeError('Exactly500 finite conditional draws required')
        if 'mixture_fraction' in key and not ((value>=0)&(value<=1)).all():raise RuntimeError('Draw purity must be0–1')
    projection_keys={'S_draws','E_alpha_draws','E_beta_draws'}
    if projection_keys.intersection(arrays):
        if not projection_keys.issubset(arrays):raise RuntimeError('Supply all three projection/displacement draw arrays together')
        if not np.allclose(arrays['S_draws']+arrays['E_alpha_draws']+arrays['E_beta_draws'],1,atol=1e-10,rtol=0):
            raise RuntimeError('Conditional projection draw orientation failed')
    rows=[];cov=covariates(gate)
    for k in range(500):
        q=d.copy()
        for key,value in arrays.items():
            col=key.removesuffix('_draws');q[col]=value[k]
        q=scaled(q)
        row,_=fit(q,Y,['S_point1']+cov);row['draw']=k;row['model']='primary_conditional_draw';rows.append(row)
        if 'C_full_composition_draws' in arrays:
            row,_=fit(q,Y,['S_point1']+cov+['C_full_composition'])
            row['draw']=k;row['model']='full_composition_sensitivity_draw';rows.append(row)
        if gate['analysis_branch']=='source13_exploratory':
            row,_=fit(q,Y,['S_point1']+cov+['alpha_mixture_fraction','beta_mixture_fraction'])
            row['draw']=k;row['model']='source13_add_purities_draw';rows.append(row)
    summary={'status':'COMPUTED','draws':500,'scope':'Conditional composition scenarios, not guaranteed physical-purity confidence intervals; draw quantiles and HC3 envelopes are not a combined95%CI','models':{}}
    for name in sorted(set(r['model'] for r in rows)):
        good=[r for r in rows if r['model']==name and r['status']=='ESTIMATED']
        v={'estimable_draws':len(good),'failed_draws':500-len(good)}
        if good:
            v.update(beta_draw_quantile_2_5=float(np.quantile([r['beta'] for r in good],.025)),
                     beta_draw_quantile_97_5=float(np.quantile([r['beta'] for r in good],.975)),
                     minimum_conditional_CI_low=float(min(r['ci_low'] for r in good)),
                     maximum_conditional_CI_high=float(max(r['ci_high'] for r in good)))
        summary['models'][name]=v
    return rows,summary


def clean_json(value):
    if isinstance(value,dict):return {k:clean_json(v) for k,v in value.items()}
    if isinstance(value,list):return [clean_json(v) for v in value]
    if isinstance(value,(float,np.floating)) and not np.isfinite(value):return None
    if isinstance(value,np.generic):return value.item()
    return value


def run(gate_path, output_dir):
    gate=validate_gate(gate_path)
    out=Path(output_dir).resolve()
    if not out.is_relative_to(BASE.resolve()) or out==BASE.resolve():raise RuntimeError('Outputs must be in a new aa_analysis subfolder')
    if out.exists() and any(out.iterdir()):raise RuntimeError('Refusing to overwrite a nonempty analysis output folder')
    d=scaled(load_accepted_data(gate))
    rows=all_fixed_models(d,gate)
    loo,boot,bs=donor_robustness(d,gate)
    draws,ds=conditional_purity_models(d,gate)
    out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(rows).to_csv(out/'fixed_models.tsv',sep='\t',index=False)
    pd.DataFrame(loo).to_csv(out/'leave_one_donor_out.tsv',sep='\t',index=False)
    pd.DataFrame(boot).to_csv(out/'whole_donor_bootstrap.tsv',sep='\t',index=False)
    if draws:pd.DataFrame(draws).to_csv(out/'conditional_purity_draw_models.tsv',sep='\t',index=False)
    primary_complete=d[[Y,'S_point1']+covariates(gate)].notna().all(axis=1)
    report={'completed_utc':datetime.now(timezone.utc).isoformat(),'gate_sha256':sha(gate_path),'gate':gate,
            'code_sha256':sha(__file__),'n_frozen_donors':len(d),'included_primary_donors':d.loc[primary_complete,'donor'].tolist(),
            'primary_missing_outcome_donors':d.loc[d[Y].isna(),'donor'].tolist(),
            'primary_missing_model_covariate_donors':d.loc[d[Y].notna()&~primary_complete,'donor'].tolist(),
            'bootstrap':bs,'conditional_purity':ds,'primary':rows[0],
            'inference':'Exploratory preparation-state association conditional on supplied exposure/composition. Does not establish intrinsic identity erosion, causality, expression, alpha-cell autonomy or independent functional replication.'}
    (out/'ANALYSIS_REPORT.json').write_text(json.dumps(clean_json(report),indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(json.dumps(clean_json(rows[0]),indent=2,allow_nan=False))


def self_test():
    from synthetic_checks import main
    main()


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--self-test',action='store_true');parser.add_argument('--gate');parser.add_argument('--output')
    args=parser.parse_args()
    if args.self_test:
        if args.gate or args.output:parser.error('Self-test cannot be combined with actual input flags')
        self_test()
    elif args.gate and args.output:run(args.gate,args.output)
    else:parser.error('Use --self-test, or explicitly --gate MODEL_GATE.json --output new_output_folder')
