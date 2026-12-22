"""Combine fixed model tables and apply only the locked multiplicity families."""
import json
import pandas as pd
from statsmodels.stats.multitest import multipletests
from common import BASE, write_json


def main():
    tables = []
    for name in ['analysis1', 'analysis2']:
        table = pd.read_csv(BASE/'results'/name/'models.tsv', sep='\t')
        table.insert(0, 'analysis_set', name)
        tables.append(table)
    results = pd.concat(tables, ignore_index=True)
    if not results.model_id.is_unique:
        raise RuntimeError('Model identifiers must be globally unique.')
    primary_ids = ['A1_PRIMARY_HPAP', 'A2_PRIMARY_CONDITIONAL']
    secondary_ids = ['A1_SECONDARY_KCL_NONLINEAR', 'A2_SECONDARY_HB_CA_INTERACTION']
    results['p_Holm_two_primaries'] = float('nan')
    results['q_BH_two_secondaries'] = float('nan')
    for identifiers, method, column in [
        (primary_ids, 'holm', 'p_Holm_two_primaries'),
        (secondary_ids, 'fdr_bh', 'q_BH_two_secondaries'),
    ]:
        rows = results.set_index('model_id').reindex(identifiers)

        p = pd.to_numeric(rows.p, errors='coerce').fillna(1.0).to_numpy()
        adjusted = multipletests(p, method=method)[1]
        for identifier, value in zip(identifiers, adjusted):
            mask = results.model_id.eq(identifier) & results.p.notna()
            results.loc[mask, column] = float(value)
    results.to_csv(BASE/'results/all_models_with_multiplicity.tsv', sep='\t', index=False)
    report = {'primary_family': primary_ids, 'primary_method': 'Holm',
              'secondary_family': secondary_ids, 'secondary_method': 'Benjamini-Hochberg',
              'other_models': 'Prespecified external estimates and sensitivities; no primary substitution.',
              'models': json.loads(results.to_json(orient='records', double_precision=15))}
    write_json(BASE/'results/combined_summary.json', report)
    print(results[results.model_id.isin(primary_ids+secondary_ids)][
        ['model_id','n','beta','ci_low','ci_high','p','p_Holm_two_primaries','q_BH_two_secondaries']
    ].to_string(index=False))


if __name__ == '__main__':
    main()
