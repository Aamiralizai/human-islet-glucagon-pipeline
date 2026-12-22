"""Descriptive missingness audit of the previous77 versus canonical65 donors.

No association fits, weighting, exclusions based on outcomes, or new endpoints.
"""
from pathlib import Path
from datetime import datetime, timezone
import json
import numpy as np
import pandas as pd
from common import BASE, write_json, sha256


def run():
    data = BASE / 'data'
    out = BASE / 'results/analysis2'
    donor = pd.read_csv(data / 'HumanIslets_donor.csv', keep_default_na=False, na_values=['NA', ''])
    ephys = pd.read_csv(data / 'HumanIslets_ephys_donor.csv')
    cells = pd.read_csv(data / 'HumanIslets_public_ephys_cell.csv')
    exo = 'total_exocytosis_fF_pF_donor'
    ca = 'calcium_entry_pC_pF_donor'
    size = 'cell_size_pF_donor'
    frame = ephys.loc[ephys.cell_type.eq('Alpha') & ephys.glucose_mM.eq(5)].merge(donor, on='record_id', validate='many_to_one')
    mask = (frame.donorage.ge(18) & frame.diagnosis.isin(['None', 'Type2'])
            & frame.donorsex.isin(['Male', 'Female'])
            & np.isfinite(frame[['hba1c', 'donorage', 'bodymassindex', exo]]).all(axis=1))
    previous = frame.loc[mask].copy().sort_values('record_id')
    previous['in_canonical65'] = np.isfinite(previous[[ca, size]]).all(axis=1)
    if len(previous) != 77 or previous.in_canonical65.sum() != 65:
        raise ValueError('The fixed77/65 coverage cohorts do not reconstruct.')
    alpha_cells = cells.loc[cells.cell_type.eq('Alpha') & cells.glucose_mM.eq(5)].copy()
    totals = alpha_cells.groupby('record_id').size()
    paired_mask = np.isfinite(alpha_cells[[exo, ca, size]]).all(axis=1)
    pair_counts = alpha_cells.loc[paired_mask].groupby('record_id').size()
    previous['public_display_alpha_cells_5mM'] = previous.record_id.map(totals).fillna(0).astype(int)
    previous['public_display_complete_paired_cells_5mM'] = previous.record_id.map(pair_counts).fillna(0).astype(int)
    previous['missing_archived_calcium'] = ~np.isfinite(previous[ca])
    previous['missing_archived_cell_size'] = ~np.isfinite(previous[size])
    previous['missing_fields'] = previous.apply(lambda r: ';'.join(
        [name for name, missing in [(ca, r.missing_archived_calcium), (size, r.missing_archived_cell_size)] if missing]), axis=1)
    keep = ['record_id', 'rrid', 'diagnosis', 'hba1c', 'donorage', 'donorsex', 'bodymassindex',
            'in_canonical65', 'missing_fields', 'missing_archived_calcium', 'missing_archived_cell_size',
            'public_display_alpha_cells_5mM', 'public_display_complete_paired_cells_5mM']
    previous[keep].to_csv(out / 'coverage_all_77_donors.tsv', sep='\t', index=False)
    excluded = previous.loc[~previous.in_canonical65]
    excluded[keep].to_csv(out / 'coverage_12_excluded_donors.tsv', sep='\t', index=False)
    summaries = []
    for label, group in [('previous77', previous), ('canonical65', previous.loc[previous.in_canonical65]), ('excluded12', excluded)]:
        summaries.append({'cohort': label, 'donors': len(group),
            'reported_controls': int(group.diagnosis.eq('None').sum()), 'reported_Type2': int(group.diagnosis.eq('Type2').sum()),
            'HbA1c_min_percent': float(group.hba1c.min()), 'HbA1c_max_percent': float(group.hba1c.max()),
            'HbA1c_mean_percent': float(group.hba1c.mean()), 'HbA1c_median_percent': float(group.hba1c.median()),
            'HbA1c_at_least6p5_count': int(group.hba1c.ge(6.5).sum()),
            'age_min': float(group.donorage.min()), 'age_max': float(group.donorage.max()),
            'female_donors': int(group.donorsex.eq('Female').sum()),
            'public_display_alpha_cells_5mM': int(group.public_display_alpha_cells_5mM.sum()),
            'public_display_complete_paired_cells_5mM': int(group.public_display_complete_paired_cells_5mM.sum()),
            'missing_archived_calcium': int(group.missing_archived_calcium.sum()),
            'missing_archived_cell_size': int(group.missing_archived_cell_size.sum())})
    pd.DataFrame(summaries).to_csv(out / 'coverage_cohort_comparison.tsv', sep='\t', index=False)
    report = {'scope': 'Descriptive missingness and coverage only; no association fit, significance test, IPW, new outcome or cohort revision.',
        'cohorts': summaries, 'excluded_ids': excluded.record_id.tolist(),
        'meaning': 'The earlier77-donor5mM exocytosis model and new65-donor calcium-complete model differ in cohort. Comparing their p-values cannot isolate the role of calcium adjustment.',
        'same_cohort_comparator': 'A2_SENS_SAME_COHORT_NO_CA uses exactly the65 primary donors; its result does not clearly localize the Hb association downstream of calcium.',
        'current_cell_release_caveat': 'Some excluded donors have jointly complete cells in the separately retrieved public display table, but archived donor covariates remain missing. They are not added to the frozen65-cohort analysis.',
        'documentation_caveat': 'The resource describes broader electrophysiology panels for later donors, but no exact causal explanation for an individual missing measurement is inferred.'}
    write_json(out / 'coverage_audit.json', report)


    inventory = [{'path': p.relative_to(BASE).as_posix(), 'bytes': p.stat().st_size,
                  'sha256': sha256(p)} for p in sorted(out.iterdir())
                 if p.is_file() and p.name != 'output_manifest.json']
    write_json(out / 'output_manifest.json', {
        'created_utc': datetime.now(timezone.utc).isoformat(),
        'plan_sha256': sha256(BASE / 'plans/Analysis_plan.txt'),
        'script_sha256': sha256(BASE / 'code/analysis2_coupling.py'),
        'coverage_script_sha256': sha256(Path(__file__)), 'files': inventory})
    print(pd.DataFrame(summaries).to_string(index=False))


if __name__ == '__main__':
    run()
