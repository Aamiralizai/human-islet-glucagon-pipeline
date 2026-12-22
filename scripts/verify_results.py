"""Verify scientific invariants and compare available audited reference tables."""
from pathlib import Path
import argparse
from collections import Counter
import hashlib
import json
import sys
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
from pandas.testing import assert_frame_equal

ROOT = Path(__file__).resolve().parents[1]
COV = ['hba1c', 'age', 'male', 'bmi', 'isolation_year']
PER10 = 10 / 10.929
PUBLICATION_PANELS = {
    'Figure1': 'abcdefgh', 'Figure2': 'abcdefghi', 'Figure3': 'abcdefghi',
    'Figure4': 'abcdefghi', 'Figure5': 'abcdefghi',
    'SupplementFigure1': 'abcdef', 'SupplementFigure2': 'abcdefgh',
    'SupplementFigure3': 'abcdef', 'SupplementFigure4': 'abcdefghi',
    'SupplementFigure5': 'abcdefghi', 'Graphical_abstract_MolMetab_r4_FINAL': 'abc',
}


def check_publication_manifest(folder, expected_panels=None):
    """Check generated figure identity, vector formats, panel labels and integrity.

    The optional expected mapping supports synthetic integrity tests; real runs
    always validate the complete declared publication figure collection.
    """
    from PIL import Image
    folder = Path(folder).resolve()
    expected = PUBLICATION_PANELS if expected_panels is None else expected_panels
    errors, counts = [], {}
    manifest_path = folder / 'figure_manifest.json'
    if not manifest_path.is_file():
        return dict(passed=False, errors=['Missing figure_manifest.json'], figure_count=0, panel_counts={})
    try:
        report = json.loads(manifest_path.read_text(encoding='utf-8'))
        figures = report['figures']
        if report.get('figure_count') != len(expected) or len(figures) != len(expected):
            errors.append('Unexpected publication figure count')
        names = [item['figure'] for item in figures]
        if len(set(names)) != len(names) or set(names) != set(expected):
            errors.append('Figure identities do not match the declared collection')
        for item in figures:
            name = item['figure']
            if name not in expected:
                continue
            letters = list(expected[name])
            counts[name] = len(item.get('panel_labels', []))
            if Counter(item.get('panel_labels', [])) != Counter(letters):
                errors.append(f'{name}: manifest panel labels differ from expected labels')
            panel_sources = item.get('panels')
            if not isinstance(panel_sources, dict) or not panel_sources:
                errors.append(f'{name}: missing panel source metadata')
            else:
                covered = []
                for label, source in panel_sources.items():
                    if not source:
                        errors.append(f'{name}: empty panel source metadata')
                    tokens = label.split(',')
                    if all(token.strip() in letters for token in tokens):
                        covered += [token.strip() for token in tokens]
                if set(covered) != set(letters):
                    errors.append(f'{name}: source metadata does not cover every panel')
            outputs = item.get('outputs', [])
            actual_names = [entry.get('file') for entry in outputs]
            expected_names = [name + suffix for suffix in ['.svg', '.pdf', '.png']]
            if sorted(actual_names) != sorted(expected_names):
                errors.append(f'{name}: expected one SVG, PDF and PNG')
                continue
            for entry in outputs:
                path = (folder / entry['file']).resolve()
                if path.parent != folder or not path.is_file():
                    errors.append(f'{name}: missing or nonlocal figure output')
                    continue
                content = path.read_bytes()
                if len(content) != entry['bytes'] or hashlib.sha256(content).hexdigest() != entry['sha256']:
                    errors.append(f'{name}: file hash/size differs from rendering manifest')
                if path.suffix == '.svg':
                    root = ET.fromstring(content)
                    if root.tag != '{http://www.w3.org/2000/svg}svg':
                        errors.append(f'{name}: invalid SVG root')
                    if root.findall('.//{http://www.w3.org/2000/svg}image'):
                        errors.append(f'{name}: SVG contains embedded raster images')
                    if not root.findall('.//{http://www.w3.org/2000/svg}path'):
                        errors.append(f'{name}: SVG has no vector paths')
                    visible = [''.join(node.itertext()).strip() for node in root.findall('.//{http://www.w3.org/2000/svg}text')]
                    found = Counter(label for label in visible if label in letters)
                    if found != Counter(letters):
                        errors.append(f'{name}: actual SVG panel letters differ from the declared labels')
                elif path.suffix == '.png':
                    with Image.open(path) as image:
                        dpi = image.info.get('dpi', (0, 0))
                        if image.format != 'PNG' or min(image.size) < 300 or not all(abs(value-300) < 1 for value in dpi):
                            errors.append(f'{name}: PNG is not the expected 300 dpi render')
                elif not content.startswith(b'%PDF'):
                    errors.append(f'{name}: invalid PDF header')
    except (OSError, ValueError, KeyError, TypeError, ET.ParseError) as exc:
        errors.append(str(exc))
    return dict(passed=not errors, errors=errors, figure_count=len(counts), panel_counts=counts,
                expected_figure_count=len(expected), formats=['SVG vector', 'PDF', 'PNG 300 dpi'])


def read(path):
    return pd.read_csv(path, sep='\t' if Path(path).suffix == '.tsv' or str(path).endswith('.tsv.gz') else ',')


def normalize_table(frame, relative_path):
    frame = frame.copy()
    if Path(relative_path).name == 'censor_explicit_source_markings.tsv' and 'source' in frame:
        def portable(value):
            value = str(value).replace('\\', '/')
            marker = 'code/data/raw/'
            if marker not in value:
                raise ValueError('Unrecognized source-file identity in censoring audit')
            return marker + value.split(marker, 1)[1]
        frame['source'] = frame.source.map(portable)
    return frame


def compare_references(output, reference, expected, require_all):
    compared, differences = [], []
    for item in expected:
        rel = item['path']
        prior = reference / rel
        if not prior.is_file():
            if require_all:
                differences.append(dict(table=rel, error='Missing from full reference results'))
            continue
        try:
            fresh = normalize_table(read(output / rel), rel)
            old = normalize_table(read(prior), rel)
            for frame in (fresh, old):
                if "analysis" in frame:
                    frame["analysis"] = frame["analysis"].replace({
                        r"^exclude_discrepant\d{3}$": "exclude_metadata_discrepancy",
                        r"^frozen_primary_exclude_duplicate\d{3}$": "frozen_primary_exclude_eligible_duplicate",
                        r"^AA_only_expanded_exclude_duplicate\d{3}$": "AA_only_expanded_exclude_eligible_duplicate",
                        r'^include shortened challenge HPAP-\d{3}$': 'include shortened challenge',
                    }, regex=True)
            assert_frame_equal(fresh, old, check_exact=False, rtol=1e-10, atol=1e-12)
            compared.append(rel)
        except Exception as exc:
            differences.append(dict(table=rel, error=str(exc)[:500]))
    return dict(scope='all 72 analytical tables' if require_all else 'curated public aggregate tables',
                compared_count=len(compared), compared=compared, differences=differences,
                passed=not differences and (len(compared) == 72 if require_all else len(compared) > 0),
                rtol=1e-10, atol=1e-12)


def independent_hc3(x, y, coefficient=1):
    inverse = np.linalg.pinv(x)
    beta = inverse @ y
    residual = y - x @ beta
    leverage = np.sum(x * inverse.T, axis=1)
    se = np.sqrt(np.sum((inverse[coefficient] * residual / (1 - leverage)) ** 2))
    return beta[coefficient], se


def verify(source, output, reference=None, require_publication_figures=False):
    checks = []
    def check(name, passed, detail=None):
        checks.append(dict(check=name, passed=bool(passed), detail=detail))
        print(name, bool(passed), flush=True)

    expected = json.loads((ROOT / 'manifests/expected_outputs.json').read_text())['tables']
    schema_errors = []
    for item in expected:
        try:
            frame = read(output / item['path'])
            if len(frame) != item['rows'] or list(frame.columns) != item['columns']:
                schema_errors.append(item['path'])
        except Exception as exc:
            schema_errors.append(dict(table=item['path'], error=str(exc)))
    check('All 72 declared table schemas and row counts reproduced', len(expected) == 72 and not schema_errors, schema_errors)
    retained = output / 'retained_analyses'
    evidence, tables = retained / 'evidence', retained / 'tables'
    features = read(evidence / 'donor_features_and_manifest.tsv').set_index('donor')
    cohort = features[features.primary_eligible].copy()
    check('Frozen primary cohort', len(cohort) == 112 and cohort.index.is_unique
          and cohort.group.eq('T2D').sum() == 43)
    long = read(source / 'code/data/processed/perifusion_long.tsv.gz')
    glucagon = long[(long.lab == 'Penn') & (long.hormone == 'glucagon')]
    values = glucagon.pivot(index='donor', columns='fraction', values='value').reindex(cohort.index)
    for columns in [list(range(1, 13)), list(range(14, 44))]:
        for donor in values.index:
            row = values.loc[donor, columns].to_numpy(float)
            finite = np.isfinite(row)
            values.loc[donor, columns] = np.interp(columns, np.asarray(columns)[finite], row[finite])
    outcome = np.log(values[list(range(14, 44))].to_numpy() + 2).mean(1) - np.log(values[list(range(1, 13))].to_numpy() + 2).mean(1)
    check('Observed AA phenotype independently reconstructed', np.allclose(outcome, cohort.log_aa_increment, atol=1e-12))
    primary = read(tables / 'T02_primary_and_matched_sensitivities.tsv')
    for label, mask in [('all', np.ones(len(cohort), bool)), ('T2D', cohort.group.eq('T2D').to_numpy())]:
        x = np.column_stack([np.ones(mask.sum()), cohort.loc[mask, COV].to_numpy(float)])
        beta, se = independent_hc3(x, outcome[mask])
        row = primary[(primary.analysis == label) & (primary.outcome == 'log_aa_increment')].iloc[0]
        check('Independent OLS and HC3: ' + label, np.isclose(beta * PER10, row.beta, atol=1e-11)
              and np.isclose(se * PER10, row.se, atol=1e-11))
    count, bad = 0, []
    for path in (source / 'code/data/raw/hpap/hpapdata').glob('*/Islet Studies/Islet physiology studies/Perifusions/*_Perifusion_data.csv'):
        frame = pd.read_csv(path)
        frame = frame[pd.to_numeric(frame['Time (min)'], errors='coerce').notna()].copy()
        donor = path.name.split('_')[0]
        for hormone in ['Glucagon', 'Insulin']:
            columns = [c for c in frame if c.strip().startswith(hormone + ' Release')]
            if not columns:
                continue
            raw = pd.to_numeric(frame[columns[0]], errors='coerce').to_numpy()
            processed = long[(long.lab == 'Penn') & (long.hormone == hormone.lower()) & (long.donor == donor)].sort_values('fraction').value.to_numpy()
            if len(raw) == len(processed):
                count += len(raw)
                if not np.allclose(raw, processed, equal_nan=True, atol=1e-12):
                    bad.append([donor, hormone])
    check('Raw Penn numeric observations agree with processed values', count > 40000 and not bad,
          dict(compared_observations=count, mismatches=bad))
    draws = read(evidence / 'topic5_simulation_draws.tsv')
    summary = read(evidence / 'topic5_simulation_summary.tsv')
    check('Full controlled benchmark regenerated', len(draws) == 24000
          and summary.valid.eq(500).all() and summary.failures.eq(0).all())
    coverage_ok = True
    for row in summary.itertuples():
        subset = draws[(draws.scenario == row.scenario) & (draws.delta == row.delta)
                       & (draws.method == row.method) & (draws.target == row.target)]
        coverage_ok &= np.isclose(np.mean(abs(subset.estimate - subset.truth) <= 1.96 * subset.se), row.coverage)
        coverage_ok &= np.isclose(np.sqrt(np.mean((subset.estimate - subset.truth) ** 2)), row.RMSE)
    check('Benchmark summaries independently reconstructed', coverage_ok)
    null = read(tables / 'construction_null_summary.tsv')
    check('Construction null reproduced', len(null) == 4 and null.optimizer_failures.eq(0).all()
          and np.isclose(null.iloc[0].congruence_axis1, .9137893278656615, atol=1e-8))
    pooled = read(tables / 'T04_censoring_MI_seed_stability.tsv')
    mi_ok = True
    for seed in [17, 20261113, 20261114]:
        draws = read(tables / f'censor_MI_draws_seed{seed}.tsv')
        for (sample, target), group in draws.groupby(['sample', 'target']):
            row = pooled[(pooled.seed == seed) & (pooled['sample'] == sample) & (pooled.target == target)].iloc[0]
            total = group.variance.mean() + (1 + 1 / len(group)) * group.beta.var(ddof=1)
            mi_ok &= np.isclose(row.beta, group.beta.mean(), atol=1e-12) and np.isclose(row.se, np.sqrt(total), atol=1e-12)
    check('Conditional imputation Rubin pooling independently verified', mi_ok)
    check('Temporal direct contrast retains uncertainty', pooled[pooled.target == 'early_minus_late'].ci_high.gt(0).all())
    expression = read(tables / 'T07_sorted_alpha_expression_corrected.tsv')
    check('Complete corrected 36-gene panels', expression.groupby('phenotype').size().eq(36).all()
          and expression.gene.eq('CACNA1C').sum() == 3)
    prediction = read(tables / 'T11_corrected_prediction.tsv')
    check('Prediction improvement intervals retain zero', prediction.iloc[1:].delta_R2_ci_low.lt(0).all()
          and prediction.iloc[1:].delta_R2_ci_high.gt(0).all())
    external = output / 'analysis/humanislets'
    external_result = json.loads((external / 'results.json').read_text())['primary']
    data = read(external / 'primary_donor_data.csv')
    x = np.column_stack([np.ones(len(data)), data.hba1c * 10.929 / 10, data.donorage,
                         data.donorsex.eq('Male').astype(float), data.bodymassindex]).astype(float)
    beta, se = independent_hc3(x, data.total_exocytosis_fF_pF_donor.to_numpy(float))
    check('HumanIslets primary independent OLS and HC3', len(data) == 77 and data.record_id.is_unique
          and np.isclose(beta, external_result['beta'], atol=1e-10)
          and np.isclose(se, external_result['se'], atol=1e-10))
    check('HumanIslets result retains inconclusive interval', external_result['ci_low'] < 0 < external_result['ci_high'])
    for label, path in [('HumanIslets', external / 'verification_results.json'),
                        ('Source and sensitivity audit', output / 'audit/verification_results.json')]:
        report = json.loads(path.read_text())
        check(label + ' internal checks passed', report['passed'] == report['total']
              and all(row['passed'] for row in report['checks']), dict(passed=report['passed'], total=report['total']))
    public_reference = ROOT / 'reference_results'
    comparisons = []
    if public_reference.is_dir():
        compared = compare_references(output, public_reference, expected, False)
        comparisons.append(compared)
        check('Curated public aggregate numerical comparison', compared['passed'], compared)
    if reference is not None:
        compared = compare_references(output, reference, expected, True)
        comparisons.append(compared)
        check('Full 72-table numerical comparison', compared['passed'], compared)
    figure_files = list((retained / 'figures').glob('*.svg'))
    check('Retained SVG figures generated', len(figure_files) >= 13, dict(svg_count=len(figure_files)))
    check('External SVG figure generated', (external / 'HumanIslets_alpha_exocytosis.svg').is_file())
    if require_publication_figures or (output / 'publication_figures/figure_manifest.json').is_file():
        publication = check_publication_manifest(output / 'publication_figures')
        check('Publication multipanel figures and rendering manifest verified', publication['passed'], publication)
    report = dict(passed=sum(row['passed'] for row in checks), total=len(checks), checks=checks,
                  table_count=len(expected), reference_comparisons=comparisons,
                  scope='Numerical reproduction from declared raw and frozen processed inputs; not independent biological replication.')
    (output / 'verification_results.json').write_text(json.dumps(report, indent=2, default=lambda x: x.item()) + '\n', encoding='utf-8')
    if not all(row['passed'] for row in checks):
        raise AssertionError('Scientific verification failed; inspect verification_results.json')
    print(f'All {len(checks)} scientific checks passed.', flush=True)
    return report


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source-root', type=Path, required=True)
    ap.add_argument('--output-dir', type=Path, required=True)
    ap.add_argument('--reference-results', type=Path)
    ap.add_argument('--require-publication-figures', action='store_true',
                    help='Require the complete redesigned main/supplementary figure collection')
    args = ap.parse_args()

    sys.path.insert(0, str(ROOT))
    from run_pipeline import validate_locations
    source, output = args.source_root.resolve(), args.output_dir.resolve()
    reference = args.reference_results.resolve() if args.reference_results else None
    validate_locations(source, source, output, reference)
    verify(source, output, reference, args.require_publication_figures)


if __name__ == '__main__':
    main()
