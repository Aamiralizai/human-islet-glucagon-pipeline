"""Hypothetical precision only; no response values or fitted models are used."""
import sys
sys.dont_write_bytecode = True
from pathlib import Path
import csv
import math
import json
from statistics import NormalDist

BASE = Path(__file__).resolve().parents[1]

def main():
    out = BASE / 'results/design'
    out.mkdir(parents=True, exist_ok=True)
    z975 = NormalDist().inv_cdf(.975)
    z80 = NormalDist().inv_cdf(.8)
    rows = []
    counts = json.loads((BASE / 'results/purity/purity_summary.json').read_text(encoding='utf-8'))
    for label, n in (
        ('both_exact_prep_continuous_purity', counts['both_exact_continuous_purity_available']),
        ('both_highest_display_bin_only', counts['both_highest_display_bin_no_threshold_adopted']),
        ('all_adult_candidates', counts['adult_paired_candidates']),
    ):
        for k in (0, 3, 5):
            se = 1 / math.sqrt(n - k - 3)
            rows.append({
                'metadata_subset': label,
                'hypothetical_independent_donors': n,
                'covariates_conditioned_on': k,
                'approx_95CI_lower_if_observed_partial_r_zero': -math.tanh(z975 * se),
                'approx_95CI_upper_if_observed_partial_r_zero': math.tanh(z975 * se),
                'approx_abs_partial_r_for_80percent_power_two_sided_0.05': math.tanh((z975 + z80) * se),
            })
    with (out / 'hypothetical_correlation_precision.tsv').open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    (out / 'ASSUMPTIONS.md').write_text(
        '# Hypothetical design precision\n\n'
        'This is a Fisher-z normal approximation for one prespecified donor-level correlation or partial correlation: '
        'SE(z) = 1/sqrt(n-k-3), with k conditioned covariates. It uses no measured outcomes, effect estimates or fitted models. '
        'The power approximation uses tanh((z0.975+z0.8)/sqrt(n-k-3)); it is illustrative, not a validated minimum sample-size rule. '
        'It assumes independent donors and a correctly specified correlation model; small-sample approximation, measurement error, '
        'purity, assay effects, confounding and multiple testing can make practical performance worse. '
        'Sample sizes come from the metadata-only purity summary (exact-source continuous-purity pairs, '
        'pairs in the highest displayed bins, and all adult candidates); they do not establish final eligibility. '
        'The actual purity audit may change these counts. No threshold is tuned using this calculation.\n', encoding='utf-8')
    print('Wrote hypothetical precision rows; no outcomes loaded.')

if __name__ == '__main__':
    main()
