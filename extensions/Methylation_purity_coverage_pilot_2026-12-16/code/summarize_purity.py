"""Independent metadata-only summary; bins are never converted to purity values."""
import sys
sys.dont_write_bytecode = True
from pathlib import Path
import csv
import json
import math
import statistics
from collections import Counter

BASE = Path(__file__).resolve().parents[1]

def number(value):
    try:
        x = float(value)
        return x if math.isfinite(x) else None
    except (ValueError, TypeError):
        return None

def describe(values):
    values = [v for v in values if v is not None]
    return {'n': len(values), 'min': min(values) if values else None,
            'median': statistics.median(values) if values else None,
            'max': max(values) if values else None}

def main():
    source = BASE / 'source_purity/tables/adult_paired_candidate_preparations.tsv'
    with source.open(encoding='utf-8', newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    grouped = {}
    for row in rows:
        donor, cell = row['donor'], row['cell_type']
        assert cell in ('alpha', 'beta')
        assert cell not in grouped.setdefault(donor, {}), 'Duplicate cell preparation: ' + donor
        assert float(row['age']) >= 18
        p = number(row['continuous_DNA_UXM_estimated_purity'])
        assert (p is not None) == (row['exact_sample_purity_link_verified'] == 'True')
        if p is not None:
            assert 0 <= p <= 1
            target = number(row.get('uxm.' + cell))
            assert target is not None and abs(p - target) < 1e-9, 'Target-cell purity mismatch'
        grouped[donor][cell] = row
    paired = []
    for donor, cells in sorted(grouped.items()):
        assert set(cells) == {'alpha', 'beta'}
        a, b = cells['alpha'], cells['beta']
        assert a['assay'] == b['assay'], 'Cross-protocol pairing requires separate handling'
        ap = number(a['continuous_DNA_UXM_estimated_purity'])
        bp = number(b['continuous_DNA_UXM_estimated_purity'])
        paired.append({
            'donor': donor, 'age': a['age'], 'group_as_in_r4_metadata': a['group'], 'assay': a['assay'],
            'alpha_prep_id': a['prep_id'], 'beta_prep_id': b['prep_id'],
            'alpha_display_purity_bin': a['purity_display_bin'], 'beta_display_purity_bin': b['purity_display_bin'],
            'alpha_exact_prep_DNA_purity': ap, 'beta_exact_prep_DNA_purity': bp,
            'both_exact_prep_continuous_purity_available': ap is not None and bp is not None,
            'both_display_bin_75_to_100': a['purity_display_bin'] == b['purity_display_bin'] == '75%-100%',
            'minimum_exact_prep_purity_if_both_available': min(ap, bp) if ap is not None and bp is not None else None,
            'alpha_published_average_CpG_coverage': number(a['published_average_CpG_coverage']),
            'beta_published_average_CpG_coverage': number(b['published_average_CpG_coverage']),
        })
    out = BASE / 'results/purity'
    out.mkdir(parents=True, exist_ok=True)
    with (out / 'paired_metadata_summary.tsv').open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(paired[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(paired)
    summary = {
        'adult_paired_candidates': len(paired), 'candidate_preparations': len(rows),
        'both_exact_continuous_purity_available': sum(r['both_exact_prep_continuous_purity_available'] for r in paired),
        'both_highest_display_bin_no_threshold_adopted': sum(r['both_display_bin_75_to_100'] for r in paired),
        'candidate_protocol_counts': dict(Counter(r['assay'] for r in paired)),
        'exact_pair_protocol_counts': dict(Counter(r['assay'] for r in paired if r['both_exact_prep_continuous_purity_available'])),
        'candidate_group_counts_as_in_r4_metadata': dict(Counter(r['group_as_in_r4_metadata'] for r in paired)),
        'exact_pair_group_counts_as_in_r4_metadata': dict(Counter(r['group_as_in_r4_metadata'] for r in paired if r['both_exact_prep_continuous_purity_available'])),
        'exact_prep_purity_by_cell': {c: describe(number(r['continuous_DNA_UXM_estimated_purity']) for r in rows if r['cell_type'] == c) for c in ('alpha', 'beta')},
        'display_purity_bin_counts_by_cell': {c: dict(Counter(r['purity_display_bin'] for r in rows if r['cell_type'] == c)) for c in ('alpha', 'beta')},
        'no_functional_outcomes_read': True,
        'interpretation': 'Availability and provenance summary only; no final biological eligibility threshold has been applied.'
    }
    (out / 'purity_summary.json').write_text(json.dumps(summary, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(summary, indent=2))

if __name__ == '__main__':
    main()
