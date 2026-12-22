"""Reconcile existing provenance audits and fixed sensitivities for revision r4.

Original source files are read only. No exposure/outcome-dependent window or
cohort selection is performed. The frozen primary cohort remains unchanged.
"""
from pathlib import Path
import argparse
import hashlib
import json
import platform
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from release_inputs import donor_role

import numpy as np
import pandas as pd
import scipy
import statsmodels.api as sm

K = 10 / 10.929
COV = ['hba1c', 'age', 'male', 'bmi', 'isolation_year']


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--source-root', required=True, type=Path)
    ap.add_argument('--output-dir', required=True, type=Path)
    args = ap.parse_args()
    short_case = donor_role('metadata_discrepancy')
    eligible_duplicate = donor_role('duplicate_eligible')
    metadata_exclusion = 'exclude_discrepant' + short_case[-3:]
    frozen_exclusion = 'frozen_primary_exclude_duplicate' + eligible_duplicate[-3:]
    expanded_exclusion = 'AA_only_expanded_exclude_duplicate' + eligible_duplicate[-3:]
    root = args.source_root.resolve()
    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    input_hashes = {}
    checks = []

    def digest(p):
        return hashlib.sha256(p.read_bytes()).hexdigest()

    def source(rel):
        p = root / rel
        input_hashes[rel] = digest(p)
        return p

    def read(rel, **kwargs):
        return pd.read_csv(source(rel), **kwargs)

    def js(rel):
        return json.loads(source(rel).read_text(encoding='utf-8'))

    def save(df, name):
        pd.DataFrame(df).to_csv(out / name, sep='\t', index=False)

    def check(name, passed, details=None):
        checks.append(dict(check=name, passed=bool(passed), details=details))

    def fit(frame, response, analysis, sample, scale):
        q = frame.dropna(subset=COV + [response]).copy()
        x = q[COV].astype(float)
        for col in COV:
            if col != 'male':
                x[col] -= x[col].mean()
        x = sm.add_constant(x)
        model = sm.OLS(q[response], x).fit(cov_type='HC3')
        low, high = model.conf_int().loc['hba1c']
        return dict(analysis=analysis, sample=sample, scale=scale, n=len(q),
                    n_T2D=int(q.group.eq('T2D').sum()), beta=model.params.hba1c * K,
                    se=model.bse.hba1c * K, ci_low=low * K, ci_high=high * K,
                    p=model.pvalues.hba1c)

    def independent_numpy(frame, response):
        q = frame.dropna(subset=COV + [response])
        x = q[COV].to_numpy(float).copy()
        for i, col in enumerate(COV):
            if col != 'male':
                x[:, i] -= x[:, i].mean()
        x = np.column_stack([np.ones(len(q)), x])
        y = q[response].to_numpy(float)
        inv = np.linalg.inv(x.T @ x)
        beta = np.linalg.lstsq(x, y, rcond=None)[0]
        resid = y - x @ beta
        hat = np.einsum('ij,jk,ik->i', x, inv, x)
        meat = x.T @ ((resid / (1 - hat))[:, None] ** 2 * x)
        cov = inv @ meat @ inv
        se = np.sqrt(cov[1, 1])
        return beta[1] * K, se * K

    prefix = 'Validation_audit_2026-11-20/'
    d = read('data_derived/donors.tsv', sep='\t').set_index('donor')
    d['male'] = d.sex.map({'Male': 1., 'Female': 0.})
    d['year_recorded'] = d.isolation_year.notna()
    d['isolation_year'] = d.isolation_year.fillna(d.isolation_year.median())
    ids = read(prefix + 'sensitivity/frozen_donor_ids.tsv', sep='\t').donor.tolist()
    check('Frozen primary donor fixture is 112 unique donors', len(ids) == len(set(ids)) == 112)
    check('Frozen primary groups contain 69 control and 43 T2D',
          d.loc[ids].group.value_counts().to_dict() == {'control': 69, 'T2D': 43})

    long = read('code/data/processed/perifusion_long.tsv.gz', sep='\t')
    penn = long[(long.lab == 'Penn') & (long.hormone == 'glucagon')].copy()
    check('Penn donor-fraction key is unique', not penn.duplicated(['donor', 'fraction']).any())
    v = penn.pivot(index='donor', columns='fraction', values='value')
    runs = read('code/data/processed/perifusion_runs.tsv', sep='\t')
    runs = runs[(runs.lab == 'Penn') & (runs.hormone == 'glucagon')].set_index('donor')
    primary = d.loc[ids].copy()


    windows = [(f'lag_{lag}', list(range(1, 11 + lag)), list(range(12 + lag, 42 + lag)))
               for lag in range(4)]
    windows += [('conservative_core', list(range(1, 11)), list(range(14, 42)))]
    window_rows = []
    for label, basal_cols, aa_cols in windows:
        basal = v.loc[ids, basal_cols].interpolate(axis=1, limit_direction='both')
        aa = v.loc[ids, aa_cols].interpolate(axis=1, limit_direction='both')
        assert basal.notna().all().all() and aa.notna().all().all()
        for scale in ['shifted_log', 'native']:
            q = primary.copy()
            q['endpoint'] = ((np.log(aa + 2).mean(axis=1) - np.log(basal + 2).mean(axis=1))
                             if scale == 'shifted_log' else aa.mean(axis=1) - basal.mean(axis=1))
            for sample, s in [('full', q), ('T2D', q[q.group == 'T2D'])]:
                row = fit(s, 'endpoint', label, sample, scale)
                row.update(basal_fractions=f'{min(basal_cols)}-{max(basal_cols)}',
                           AA_fractions=f'{min(aa_cols)}-{max(aa_cols)}',
                           primary_convention=label == 'lag_2')
                window_rows.append(row)
    window = pd.DataFrame(window_rows)
    save(window, 'window_sensitivity_models.tsv')
    old_window = read(prefix + 'sensitivity/protocol_window_sensitivity.tsv', sep='\t')
    old_window['sample'] = old_window.analysis.str.rsplit(' ', n=1).str[-1]
    old_window['analysis'] = old_window.analysis.str.rsplit(' ', n=1).str[0]
    merge = window.merge(old_window, on=['analysis', 'sample', 'scale'], suffixes=('', '_old'))
    check('All 20 fixed window sensitivity models reproduce the November20 audit',
          len(merge) == 20 and np.allclose(merge[['beta', 'se', 'ci_low', 'ci_high', 'p']],
          merge[['beta_old', 'se_old', 'ci_low_old', 'ci_high_old', 'p_old']], atol=1e-10, rtol=1e-8))


    export = read('data_external/incoming/pankbase_donors_filtered.csv', dtype=str).replace('-', np.nan)
    export = export[export.Collections.fillna('').str.contains('HPAP')].copy()
    with_rrid = export[export.RRID.notna()].copy()
    with_rrid['RRID_normalized'] = with_rrid.RRID.astype(str).str.strip()
    by_rrid = with_rrid.set_index('RRID_normalized')
    by_id = export[export['Center Donor ID'].str.fullmatch(r'HPAP-\d+', na=False)].set_index('Center Donor ID')
    assert by_rrid.index.is_unique and by_id.index.is_unique
    chosen, methods, match_reasons = [], [], []
    for donor, row in primary.iterrows():
        local_rrid = str(row.rrid).strip() if pd.notna(row.rrid) else None
        if local_rrid in by_rrid.index:
            chosen.append(by_rrid.loc[local_rrid]); methods.append('normalized RRID')
            match_reasons.append('Exact after trimming surrounding whitespace only')
        elif donor in by_id.index:
            selected = by_id.loc[donor]
            chosen.append(selected); methods.append('HPAP identifier fallback')
            if local_rrid is None:
                match_reasons.append('Retained RRID unavailable')
            elif pd.isna(selected.RRID):
                match_reasons.append('Export RRID unavailable')
            else:
                match_reasons.append('Both RRIDs available but normalized RRID lookup did not match')
        else:
            chosen.append(pd.Series(index=export.columns, dtype=object)); methods.append('unmatched')
            match_reasons.append('Neither normalized RRID nor HPAP identifier matched')
    matched = pd.DataFrame(chosen, index=primary.index)
    meta = primary[['rrid', 'group', 'age', 'sex', 'bmi', 'hba1c']].copy()
    meta['match_method'] = methods
    meta['match_reason'] = match_reasons
    meta['retained_rrid_normalized'] = meta.rrid.astype('string').str.strip()
    meta['export_rrid'] = matched.RRID
    meta['export_rrid_normalized'] = matched.RRID.astype('string').str.strip()
    both_rrid = meta.retained_rrid_normalized.notna() & meta.export_rrid_normalized.notna()
    meta['both_present_rrid_matches'] = (meta.retained_rrid_normalized == meta.export_rrid_normalized).where(both_rrid)
    check('Both-present retained/export RRIDs agree after whitespace normalization',
          both_rrid.sum() == 107 and meta.loc[both_rrid, 'both_present_rrid_matches'].all())
    check('The first whitespace case matches by normalized RRID',
          meta.loc[donor_role('rrid_whitespace_first'), 'match_method'] == 'normalized RRID' and
          meta.loc[donor_role('rrid_whitespace_first'), 'both_present_rrid_matches'])
    check('The BioSample case is resolved by its unique normalized RRID',
          meta.loc[donor_role('rrid_whitespace_biosample'), 'match_method'] == 'normalized RRID' and
          meta.loc[donor_role('rrid_whitespace_biosample'), 'both_present_rrid_matches'] and
          matched.loc[donor_role('rrid_whitespace_biosample'), 'Center Donor ID'] == donor_role('rrid_whitespace_biosample_accession'))
    meta['export_accession'] = matched.Accession
    counts = []
    for source_col, target in [('Age (years)', 'age'), ('BMI', 'bmi'), ('HbA1C (percentage)', 'hba1c')]:
        alt = pd.to_numeric(matched[source_col], errors='coerce')
        meta['export_' + target] = alt
        ok = alt.notna() & meta[target].notna()
        same = np.isclose(meta[target], alt, atol=1e-9, rtol=0, equal_nan=False)
        counts.append(dict(variable=target, compared=int(ok.sum()), matching=int(same[ok].sum()),
                           different=int((~same[ok]).sum()), unavailable=int((~ok).sum())))
    for source_col, target in [('Gender', 'reported_gender'), ('Genetic Sex', 'genetic_sex')]:
        alt = matched[source_col].str.lower().map({'male': 'Male', 'female': 'Female'})
        meta['export_' + target] = alt
        ok = alt.notna()
        same = meta.sex == alt
        counts.append(dict(variable=target, compared=int(ok.sum()), matching=int(same[ok].sum()),
                           different=int((~same[ok]).sum()), unavailable=int((~ok).sum())))
    save(meta.reset_index(), 'metadata_donor_reconciliation.tsv')
    save(counts, 'metadata_reconciliation_counts.tsv')
    bmi_different = (meta.export_bmi.notna() & meta.bmi.notna() &
                     ~np.isclose(meta.export_bmi, meta.bmi, atol=1e-9, rtol=0))
    bmi_changes = meta.loc[bmi_different, ['group', 'bmi', 'export_bmi']].copy()
    bmi_changes['export_minus_retained_BMI'] = bmi_changes.export_bmi - bmi_changes.bmi
    bmi_changes['absolute_difference_at_least1'] = bmi_changes.export_minus_retained_BMI.abs() >= 1
    save(bmi_changes.reset_index(), 'BMI_version_discrepancies.tsv')
    count_lookup = {r['variable']: r for r in counts}
    check('All112 HbA1c values match and20 BMI values differ after normalized source matching',
          count_lookup['hba1c']['matching'] == 112 and count_lookup['bmi']['different'] == 20)
    unmatched = meta.index[meta.match_method == 'unmatched'].tolist()
    check('All112 primary donors have a source-export match', unmatched == [])
    r93 = meta.loc[short_case]
    check('The reported gender and genetic sex discrepancy is retained',
          r93.sex == 'Male' and r93.export_reported_gender == 'Female' and r93.export_genetic_sex == 'Male')

    base = v.loc[:, 1:12]
    aa = v.loc[:, 14:43]
    bf = base.interpolate(axis=1, limit_direction='both')
    af = aa.interpolate(axis=1, limit_direction='both')
    endpoint = np.log(af + 2).mean(axis=1) - np.log(bf + 2).mean(axis=1)
    primary['endpoint'] = endpoint
    metadata_models = []
    for label in ['retained_metadata', 'reported_gender_for_matched', 'all_available_export_covariates', metadata_exclusion]:
        q = primary.copy()
        if label in ['reported_gender_for_matched', 'all_available_export_covariates']:
            q['male'] = meta.export_reported_gender.map({'Male': 1., 'Female': 0.}).fillna(q.male)
        if label == 'all_available_export_covariates':
            for col in ['hba1c', 'age', 'bmi']:
                q[col] = meta['export_' + col].fillna(q[col])
        if label == metadata_exclusion:
            q = q.drop(index=short_case)
        for sample, s in [('full', q), ('T2D', q[q.group == 'T2D'])]:
            metadata_models.append(fit(s, 'endpoint', label, sample, 'shifted_log'))
    metadata_models = pd.DataFrame(metadata_models)
    save(metadata_models, 'metadata_sensitivity_models.tsv')
    old_meta = read(prefix + 'metadata/metadata_alternative_models.tsv', sep='\t')
    mm = metadata_models.merge(old_meta, on=['analysis', 'sample'], suffixes=('', '_old'))
    check('All eight clinical-export sensitivity models reproduce the prior audit',
          len(mm) == 8 and np.allclose(mm[['beta', 'ci_low', 'ci_high', 'p']],
          mm[['beta_old', 'ci_low_old', 'ci_high_old', 'p_old']], atol=1e-10, rtol=1e-8))


    eligible = d.reindex(v.index).copy()
    eligible['in_frozen_primary'] = eligible.index.isin(ids)
    eligible['canonical_protocol'] = runs.canonical.reindex(eligible.index).fillna(False).astype(bool)
    eligible['clinical_complete'] = eligible[COV].notna().all(axis=1)
    eligible['eligible_group'] = eligible.group.isin(['control', 'T2D'])
    eligible['basal_missing'] = base.isna().sum(axis=1)
    eligible['AA_missing'] = aa.isna().sum(axis=1)
    eligible['window_coverage_ok'] = ((eligible.basal_missing <= 1) & (eligible.AA_missing <= 3) &
                                      base.notna().any(axis=1) & aa.notna().any(axis=1))
    eligible['positive_measurements'] = (bf > 0).all(axis=1) & (af > 0).all(axis=1)
    eligible['AA_only_eligible'] = (eligible.canonical_protocol & eligible.clinical_complete &
                                    eligible.eligible_group & eligible.window_coverage_ok &
                                    eligible.positive_measurements)
    eligible['aa_log'] = endpoint
    eligible['aa_native'] = af.mean(axis=1) - bf.mean(axis=1)
    save(eligible.reset_index(), 'AA_eligibility_manifest.tsv')
    expanded = eligible[eligible.AA_only_eligible]
    new = expanded[~expanded.in_frozen_primary]
    check('AA expansion reproduces 130 donors,47 T2D and18 additional same-program donors',
          len(expanded) == 130 and expanded.group.eq('T2D').sum() == 47 and len(new) == 18)
    check('Every primary donor meets the fixed AA-only eligibility rule',
          eligible.loc[ids].AA_only_eligible.all())
    check('The donor with T1D is already absent from the eligible duplicate pair',
          d.loc[donor_role('duplicate_ineligible'), 'group'] == 'T1D' and donor_role('duplicate_ineligible') not in expanded.index and eligible_duplicate in expanded.index)
    check('The duplicate pair has identical deposited numeric profiles',
          np.allclose(v.loc[donor_role('duplicate_ineligible')], v.loc[eligible_duplicate], rtol=0, atol=0, equal_nan=True))
    cohort_models = []
    for label, q in [('frozen_primary', eligible.loc[ids]),
                     (frozen_exclusion, eligible.loc[ids].drop(index=eligible_duplicate)),
                     ('AA_only_expanded', expanded),
                     (expanded_exclusion, expanded.drop(index=eligible_duplicate))]:
        for sample, s in [('full', q), ('T2D', q[q.group == 'T2D'])]:
            for scale, response in [('shifted_log', 'aa_log'), ('native', 'aa_native')]:
                cohort_models.append(fit(s, response, label, sample, scale))
    cohorts = pd.DataFrame(cohort_models)
    save(cohorts, 'cohort_and_duplicate_sensitivity_models.tsv')
    corr = cohorts[(cohorts.analysis == expanded_exclusion) &
                   (cohorts['sample'] == 'full') & (cohorts.scale == 'shifted_log')].iloc[0]
    check('Corrected expanded duplicate exclusion actually reduces n from130to129', corr.n == 129)
    old_cohort = read(prefix + 'sensitivity/AA_only_eligibility_models.tsv', sep='\t')
    for label in ['frozen_primary', 'AA_only_expanded']:
        original = old_cohort[old_cohort.analysis.str.startswith(label + ' ')].copy()
        original['sample'] = original.analysis.str.rsplit(' ', n=1).str[-1]
        r = cohorts[cohorts.analysis == label].merge(original, on=['sample', 'scale'], suffixes=('', '_old'))
        check(label + ' reproduces all four original scale/group estimates', len(r) == 4 and
              np.allclose(r[['beta', 'ci_low', 'ci_high', 'p']],
                          r[['beta_old', 'ci_low_old', 'ci_high_old', 'p_old']], atol=1e-10, rtol=1e-8))
    for label, q in [('frozen_primary', eligible.loc[ids]),
                     (expanded_exclusion, expanded.drop(index=eligible_duplicate))]:
        model = cohorts[(cohorts.analysis == label) & (cohorts['sample'] == 'full') &
                        (cohorts.scale == 'shifted_log')].iloc[0]
        npbeta, npse = independent_numpy(q, 'aa_log')
        check(label + ': independent NumPy OLS/HC3 agrees',
              np.isclose(model.beta, npbeta, atol=1e-11, rtol=0) and
              np.isclose(model.se, npse, atol=1e-11, rtol=0))


    flag_rows = []
    for donor, rows in penn.groupby('donor'):
        rows = rows.sort_values('fraction')
        values = rows.value.reset_index(drop=True)
        rounded = values.dropna().round(6)
        vc = rounded.value_counts()
        replay_floor = np.nan
        deterministic_floor = np.nan
        if len(vc):
            if vc.iloc[0] >= 5 and (rounded < vc.index[0] - 1e-9).mean() <= .15:
                replay_floor = vc.index[0]
            modes = sorted(vc[vc == vc.max()].index)
            qualifying = [m for m in modes if vc.max() >= 5 and (rounded < m - 1e-9).mean() <= .15]
            if qualifying:
                deterministic_floor = min(qualifying)
        stored = rows.censored.to_numpy(bool)
        for label, floor in [('parser_replay_current_environment', replay_floor),
                             ('deterministic_smallest_qualifying_tied_mode', deterministic_floor)]:
            flagged = ((values.round(6) <= floor + 1e-9).fillna(False).to_numpy()
                       if np.isfinite(floor) else np.zeros(len(values), dtype=bool))
            disagreements = np.flatnonzero(flagged != stored)
            if len(disagreements):
                flag_rows.append(dict(donor=donor, rule=label, primary=donor in ids,
                                      stored_flags=int(stored.sum()), recomputed_flags=int(flagged.sum()),
                                      different_coordinates=len(disagreements), inferred_floor=floor,
                                      fractions=','.join(rows.iloc[disagreements].fraction.astype(str))))
    flags = pd.DataFrame(flag_rows)
    save(flags, 'flag_rule_version_comparison.tsv')
    replay = flags[flags.rule == 'parser_replay_current_environment']
    det = flags[flags.rule == 'deterministic_smallest_qualifying_tied_mode']
    check('Current modal-parser replay differs only for110 at20coordinates',
          replay.donor.tolist() == [donor_role('modal_replay')] and replay.different_coordinates.tolist() == [20])
    check('Deterministic tied-mode alternative differs for037and110 at15and20coordinates',
          dict(zip(det.donor, det.different_coordinates)) == {donor_role('tied_mode_other'): 15, donor_role('modal_replay'): 20})

    prior_source = js(prefix + 'source_audit/source_audit_summary.json')
    protocol_url = prior_source['official_protocol']
    protocol_evidence = dict(
        title='Perifusion to measure insulin and glucagon secretion rate',
        source='Doris Stoffers Lab, HPAP University of Pennsylvania protocol',
        revision_date='2020-08-10', url=protocol_url, pages=2,
        independent_web_inspection_date='2026-11-24',
        inspection_scope='Web PDF parser returned the two-page primary protocol. A direct requests response was not a PDF and was not saved as one.',
        flow_page=1, flow_mL_per_min=1,
        content_page=2,
        content_paraphrase='After the perfusion experiment, the filter and its islets are recovered and frozen for subsequent DNA and hormone assays.',
        challenge_page=2,
        challenge_paraphrase='The protocol uses an initial substrate-free wash, then a 30 min amino-acid interval without glucose, followed by higher-glucose and later secretagogues.',
        physical_two_minute_transit_delay_specified=False,
        applicability_limit='The exact protocol vintage and the identity of the aliquot contributing recorded content are not authenticated for each historical donor run.')
    (out / 'protocol_source_evidence.json').write_text(json.dumps(protocol_evidence, indent=2), encoding='utf-8')
    expected = root / 'code/data/raw/hpap/Donor_Summary_216.xlsx'
    workbook_present = expected.exists()
    check('Historical expected216-donor workbook remains absent', not workbook_present)
    provenance = [
        dict(item='Clinical-source coverage', result='112 of112 HbA1c and age values agree after RRID whitespace normalization; no unmatched donors',
             limitation='Same-donor source reconciliation, not external biological validation'),
        dict(item='BMI versions', result='20 of112 compared BMI values differ; retained metadata frozen',
             limitation='Export-covariate sensitivity reported; no silent replacement'),
        dict(item='Sex and gender fields', result='093 retainedMale matches geneticMale; export reportedgenderFemale',
             limitation='Source field retained; do not equate all recorded sex/gender/genetic fields'),
        dict(item='Collection delay', result='Primary2-fraction lag is internally coherent; actual delay undocumented',
             limitation='Fixed lag0-3 and conservative-core sensitivities; no cellular-onset inference'),
        dict(item='Hormone content', result='Published Penn protocol describes collecting islets after perifusion',
             limitation='Conditional residual content; prestimulus stores and aliquot identity not established'),
        dict(item='Inferred measurement flags', result='Stored flags frozen; parser replay110 and deterministic alternative037/110 differ',
             limitation='Rule/version dependence; no authenticated run-specific LLOQ; observed endpoint unchanged'),
        dict(item='Deposited identical pair', result='064T1D excluded by primary criteria; eligible066 removed in corrected sensitivity',
             limitation='Identical deposited traces do not establish repeatability or true donor identity'),
        dict(item='AA-only cohort expansion', result='130donors including47T2D,18 additional same-program donors',
             limitation='Sensitivity only; frozen112 primary retained; no independent replication'),
        dict(item='Historical clinical workbook', result='Expected Donor_Summary_216.xlsx absent',
             limitation='Complete original raw-to-clinical reconstruction unavailable'),
    ]
    save(provenance, 'supplement_provenance_summary.tsv')
    compact = pd.concat([metadata_models, window.drop(columns=['basal_fractions', 'AA_fractions', 'primary_convention']),
                         cohorts], ignore_index=True)
    compact = compact[compact.scale == 'shifted_log'].copy()
    compact = compact[['analysis', 'sample', 'n', 'n_T2D', 'beta', 'ci_low', 'ci_high', 'p']]
    save(compact, 'supplement_log_sensitivity_summary.tsv')
    s15 = pd.concat([metadata_models, window], ignore_index=True)
    s15 = s15[s15.scale == 'shifted_log'][['analysis', 'sample', 'n', 'n_T2D', 'beta', 'ci_low', 'ci_high', 'p']]
    s16 = cohorts[cohorts.scale == 'shifted_log'][['analysis', 'sample', 'n', 'n_T2D', 'beta', 'ci_low', 'ci_high', 'p']]
    save(s15, 'S15_protocol_metadata_sensitivity.tsv')
    save(s16, 'S16_cohort_duplicate_sensitivity.tsv')
    tables = [
        dict(table='S15', title='Fixed metadata and collection-window sensitivities',
             file='S15_protocol_metadata_sensitivity.tsv', rows=len(s15),
             note='Shifted-log observed AA-minus-basal responses; all fixed window and clinical-export alternatives shown. Native-scale models retained separately.'),
        dict(table='S16', title='Frozen and expanded cohorts with corrected duplicate exclusion',
             file='S16_cohort_duplicate_sensitivity.tsv', rows=len(s16),
             note='The primary cohort is fixed at 112. The member with T1D is already excluded. The corrected sensitivity excludes the eligible member of the duplicate pair.')]
    (out / 'supplement_audit_tables.json').write_text(json.dumps(tables, indent=2), encoding='utf-8')
    caption = ('All coefficients are observed mean log(glucagon+2) AA-minus-basal response per10mmol/mol HbA1c, '
               'with normal HC3 intervals, adjusted for age, retained sex field, BMI and isolation year. '
               'The frozen primary cohort is unchanged. Window, metadata, cohort and duplicate exclusions '
               'are prespecified audit sensitivities; no p-value-based selection. Expanded cohorts are the same program. '
               'Native-scale results are retained in the detailed machine-readable tables.')
    (out / 'supplement_table_caption.txt').write_text(caption, encoding='utf-8')

    def row_record(df, **criteria):
        mask = pd.Series(True, index=df.index)
        for col, value in criteria.items():
            mask &= df[col].eq(value)
        selected = df[mask]
        assert len(selected) == 1, criteria
        return selected.iloc[0].to_dict()

    claims = dict(
        expanded=row_record(cohorts, analysis='AA_only_expanded', sample='full', scale='shifted_log'),
        expanded_T2D=row_record(cohorts, analysis='AA_only_expanded', sample='T2D', scale='shifted_log'),
        expanded_exclude_duplicate=row_record(cohorts, analysis=expanded_exclusion, sample='full', scale='shifted_log'),
        primary_exclude_duplicate=row_record(cohorts, analysis=frozen_exclusion, sample='full', scale='shifted_log'),
        alternative_export=row_record(metadata_models, analysis='all_available_export_covariates', sample='full'),
        core_window=row_record(window, analysis='conservative_core', sample='full', scale='shifted_log'),
        metadata_counts=counts, unmatched_primary=unmatched,
        metadata_match_method_counts=meta.match_method.value_counts().to_dict(),
        metadata_match_reason_counts=meta.match_reason.value_counts().to_dict(),
        both_present_normalized_rrid_n=int(both_rrid.sum()),
        both_present_normalized_rrid_agreement=True,
        RRID_normalization_note='Trim surrounding whitespace. Both affected RRIDs resolve uniquely. One export uses a BioSample accession. Five donor-identifier fallbacks have unavailable export RRID.',
        historically_unmatched_biosample_resolved=True,
        BMI_difference_scope='All20 differences are among112 compared donors in the frozen112 primary cohort',
        BMI_absolute_difference_ge1_n=int(bmi_changes.absolute_difference_at_least1.sum()),
        BMI_absolute_difference_ge1_donors=bmi_changes.index[bmi_changes.absolute_difference_at_least1].tolist(),
        metadata_discrepancy_in_primary=True,
        original_summary216_present=workbook_present,
        lag_full_beta_range=[float(window[(window['sample'] == 'full') & (window.scale == 'shifted_log')].beta.min()),
                             float(window[(window['sample'] == 'full') & (window.scale == 'shifted_log')].beta.max())],
        protocol=protocol_url,
        protocol_statement_source=prefix + 'source_audit/source_audit_summary.json',
        protocol_vintage_and_aliquot_limit=True,
        explicit_lt_cells_in_prior_raw_audit=0,
        frozen_primary_n=112, frozen_primary_T2D_n=43, expanded_n=130, expanded_T2D_n=47,
        additional_donors=new.index.tolist(),
        correction='The earlier exclusion targeted the member with T1D who was already absent. The corrected analysis excludes the eligible member.',
        scope='Audit closure and fixed source/measurement sensitivities; not independent confirmation or a new mechanism')
    (out / 'audit_claims.json').write_text(json.dumps(claims, indent=2, default=lambda x: x.item()), encoding='utf-8')

    unchanged = all(digest(root / rel) == h for rel, h in input_hashes.items())
    check('Every input file unchanged after reconciliation', unchanged)
    manifest = [dict(path=rel, bytes=(root / rel).stat().st_size, sha256=h) for rel, h in sorted(input_hashes.items())]
    (out / 'input_manifest.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
    verify = dict(passed=sum(c['passed'] for c in checks), total=len(checks), checks=checks,
                  scientific_python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__,
                  scipy=scipy.__version__, source_unchanged=unchanged)
    (out / 'verification_results.json').write_text(json.dumps(verify, indent=2), encoding='utf-8')
    text = f'''AUDIT RECONCILIATION FOR REVISION R4
Frozen clinical primary: 112 donors, 43 T2D. Original data and dated audit outputs were not modified.

Clinical provenance: all 112 HbA1c and age values agree with the archived PanKbase export after trimming surrounding whitespace from both source RRID fields. Two retained RRIDs have trailing whitespace and each resolves uniquely after normalization. One case had been unmatched because the export uses a BioSample accession. The join now has107 normalized-RRID matches and5 donor-identifier fallbacks with export RRID unavailable, and no unmatched donors. All107 both-present RRIDs agree after normalization. Twenty BMI values differ, all within the frozen primary cohort. Three differences are at least 1 kg/m²; the other17 have absolute differences 0.01-0.18. One primary control has a stored male indicator that agrees with genetic sex and differs from reported gender. Source fields remain frozen. The all-available-export sensitivity gives beta {claims['alternative_export']['beta']:.6f}, 95% CI [{claims['alternative_export']['ci_low']:.6f},{claims['alternative_export']['ci_high']:.6f}], p={claims['alternative_export']['p']:.6g}. This reconciles the SAME donors and is not biological validation. Original Donor_Summary_216.xlsx remains absent.

Timing: fixed lag 0-3/core-window sensitivities all retain negative associations. Full-cohort shifted-log betas range {claims['lag_full_beta_range'][0]:.6f} to {claims['lag_full_beta_range'][1]:.6f}. Core beta {claims['core_window']['beta']:.6f}, 95% CI [{claims['core_window']['ci_low']:.6f},{claims['core_window']['ci_high']:.6f}], p={claims['core_window']['p']:.6g}. Internal time/fraction coherence is not an authenticated 2 min physical delay. No window was selected by significance.

Content: the previously audited 10 August 2020 Penn protocol describes recovering/filter-freezing islets after perifusion. Conditional on protocol vintage/aliquot identity, content is residual rather than authenticated prestimulus reserve. It cannot establish synthesis, reserve or causal mediation. Protocol URL: {protocol_url}

Expansion: the fixed AA-only rule yields 130 donors, 47 T2D, 18 additional same-program donors. Full beta {claims['expanded']['beta']:.6f}, 95% CI [{claims['expanded']['ci_low']:.6f},{claims['expanded']['ci_high']:.6f}], p={claims['expanded']['p']:.6g}. The frozen 112 primary is retained. The additional 18 include only 4 T2D; they do not constitute independent external validation.

Duplicate correction: The member with T1D was already absent. The corrected exclusion of the eligible member yields n={int(claims['expanded_exclude_duplicate']['n'])}, beta {claims['expanded_exclude_duplicate']['beta']:.6f}, 95% CI [{claims['expanded_exclude_duplicate']['ci_low']:.6f},{claims['expanded_exclude_duplicate']['ci_high']:.6f}], p={claims['expanded_exclude_duplicate']['p']:.6g}. Removing the eligible member from the frozen primary yields n=111. Identical deposited traces cannot establish true donor identity or assay repeatability.

Measurement flags: current modal-parser replay differs at 20 coordinates for one donor. The alternative tied-mode rule differs at 20 coordinates for that donor and at 15 for a second donor. These are different algorithms. Stored flags remain frozen and the observed endpoint ignores these flags. Neither rule authenticates laboratory LLOQ. Independent NumPy HC3 verifies the primary and corrected expanded-exclusion estimates.

Verification: {verify['passed']}/{verify['total']} checks passed. See detailed tables, explicit numerical claims, input hashes and verification records.
'''
    (out / 'Findings.txt').write_text(text, encoding='utf-8')
    integration = f'''SUGGESTED MANUSCRIPT INTEGRATION

Methods
The frozen primary clinical cohort was retained. Fixed source-audit sensitivities varied the assumed collection lag from zero to three fractions and used a conservative core AA interval. The primary two-fraction convention is internally consistent with the deposited time/fraction mapping, but the physical delay is not authenticated. Clinical metadata were cross-checked against an archived export of the same donors; available export covariates were substituted only in sensitivity analyses. Reported gender and genetic sex were retained as distinct source fields. An AA-specific coverage sensitivity required canonical protocols, complete clinical covariates, at least 11 of 12 basal and 27 of 30 AA measurements, and positive values after within-window interpolation; it did not exclude runs using inferred floor flags. Eligible members of the identical deposited glucagon pair were explicitly removed in a separate sensitivity.

Results
All 112 exported HbA1c and age values agreed with the frozen primary records after whitespace-normalized RRID matching; no donors remained unmatched. Twenty BMI values differed, including three absolute differences of at least 1 kg/m². The all-available-export covariate sensitivity retained a negative AA association (beta {claims['alternative_export']['beta']:.4f}, 95% CI {claims['alternative_export']['ci_low']:.4f} to {claims['alternative_export']['ci_high']:.4f}). Fixed lag and core-window analyses also retained negative estimates. AA-specific eligibility expanded the same-program sensitivity cohort to 130 donors, including 47 with T2D (beta {claims['expanded']['beta']:.4f}, 95% CI {claims['expanded']['ci_low']:.4f} to {claims['expanded']['ci_high']:.4f}); removal of the eligible duplicate-pair member left 129 donors and a similar estimate (beta {claims['expanded_exclude_duplicate']['beta']:.4f}, 95% CI {claims['expanded_exclude_duplicate']['ci_low']:.4f} to {claims['expanded_exclude_duplicate']['ci_high']:.4f}). These are internal sensitivities rather than independent validation.

Content limitation
The published Penn protocol describes hormone-content sampling after perifusion. Subject to protocol vintage and aliquot identity, this is residual content rather than an authenticated measure of prestimulus stores. Content adjustment therefore cannot distinguish starting reserve, prior release, synthesis or intrinsic stimulus sensing.

Measurement limitation
Stored inferred flags were frozen. Current parser replay disagreed for one primary run, while a separately specified deterministic tied-mode rule disagreed for two. Neither rule supplies an authenticated laboratory LLOQ; the observed AA endpoint does not depend on those flags. The historical 216-donor clinical workbook was unavailable, so the metadata cross-check is a same-donor source comparison rather than recovery of the complete original raw-to-clinical pipeline.
'''
    (out / 'Manuscript_integration_suggestions.txt').write_text(integration, encoding='utf-8')
    print(json.dumps(dict(output=str(out), passed=verify['passed'], total=verify['total'],
                          expanded_exclude_duplicate=claims['expanded_exclude_duplicate']), indent=2))
    if not all(c['passed'] for c in checks):
        raise SystemExit('Audit reconciliation check failed; inspect verification_results.json')


if __name__ == '__main__':
    main()
