"""Verify or reproduce the frozen public-data pipeline without network.

Measurement replay selects no AA fields. Analysis replay reproduces only the
already accepted proxy21 cohort, branch and endpoint through its gated CLI;
it never chooses a new cohort, scientific branch or external source.
"""
import sys
sys.dont_write_bytecode = True
if sys.flags.optimize:
    raise RuntimeError('Use non-optimized Python: scientific guards require assertions')
from phase_guard import BASE, sha, guard
import argparse, json, os, re, subprocess, traceback
from datetime import datetime, timezone
from pathlib import Path

BED_SHA = '339d82568f9c390e2a6bd2f6a425d0af55b2970e7fdb77c7a71f8753af9a9894'
OOD_FREEZE_SHA = '094541e83dc08a136fd1b63a2e55bb2389c6bc90b9b9f41c9c0eb83701f469a2'
CANONICAL = BASE / 'results' / 'combined_full_v3'
ORIGINAL_INFERENCE = BASE / 'reference_validation' / 'target_full'
ORIGINAL_EXPOSURE = BASE / 'exposure_measurement' / 'proxy21'
ORIGINAL_ANALYSIS = BASE / 'aa_analysis' / 'proxy21'
ORIGINAL_CONFIG = BASE / 'qa' / 'cohort_freeze' / 'proxy21_MEASUREMENT_CONFIG.json'
ORIGINAL_GATE = BASE / 'qa' / 'accepted_proxy21' / 'MODEL_GATE.json'
ORIGINAL_GATE_SHA = '98d57bc9ce13d2867e891e2e79408d171197957aaef04da3dc6e6263661ed37c'
ORIGINAL_CONFIG_SHA = '41f15fc2e99f8b109b95ecad24291504450fee50281f534095409f2d463cdab1'
RUN_ROOT = BASE / 'qa' / 'pipeline_runs'
RTOL = 1e-10
ATOL = 1e-12
SEALED = [
    ('source_resolution', 'SOURCE_RESOLUTION_MANIFEST.json'),
    ('aa_design', 'DESIGN_RELEASE_MANIFEST.json'),
    ('aa_design', 'BIOLOGICAL_PANEL_FREEZE.json'),
    ('reference_validation', 'REFERENCE_FREEZE_v1.json'),
    ('reference_validation', 'REFERENCE_FREEZE_v2.json'),
    ('reference_validation', 'REFERENCE_FREEZE_v3.json'),
    ('', 'reference_validation/COMPOSITION_PROFILE_FREEZE_v1.json'),
    ('exposure_measurement', 'CODE_RELEASE_MANIFEST.json'),
    ('aa_analysis', 'CODE_RELEASE_MANIFEST.json'),
    ('qa/target_measurement', 'TARGET_MEASUREMENT_MANIFEST.json'),
    ('qa/aa_model_review', 'AA_MODEL_REVIEW_MANIFEST.json'),
]


def utc():
    return datetime.now(timezone.utc).isoformat()


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n', encoding='utf-8')


def run_id(value):
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_]{0,63}', value):
        raise argparse.ArgumentTypeError('Run ID must be 1–64 letters/digits/underscores and start with a letter/digit')
    return value


def checked_path(base, relative):
    relative = Path(relative)
    if relative.is_absolute():
        raise RuntimeError('Absolute manifest entry rejected: ' + str(relative))
    p = (base / relative).resolve()
    if not p.is_relative_to(base.resolve()) or not p.is_file():
        raise RuntimeError('Missing/out-of-scope manifest entry: ' + str(p))
    return p


def verify_entries(base, rows):
    seen = set()
    for row in rows:
        p = checked_path(base, row['path'])
        if p in seen:
            raise RuntimeError('Duplicate manifest entry: ' + str(p))
        seen.add(p)
        if 'bytes' in row and p.stat().st_size != row['bytes']:
            raise RuntimeError('Size mismatch: ' + str(p))
        if sha(p) != row['sha256']:
            raise RuntimeError('SHA256 mismatch: ' + str(p))
    return len(seen)


def verify_manifest(base, manifest):
    data = json.loads(manifest.read_text(encoding='utf-8'))
    if not isinstance(data.get('files'), list) or not data['files']:
        raise RuntimeError('Manifest has no nonempty files list: ' + str(manifest))
    return {'path': str(manifest.relative_to(BASE)), 'files': verify_entries(base, data['files']),
            'manifest_sha256': sha(manifest)}


def verify_scientific_dependencies():
    records = [verify_manifest(BASE / folder, BASE / folder / name) for folder, name in SEALED]
    ood_path = BASE / 'reference_validation' / 'OOD_FREEZE_v1.json'
    if sha(ood_path) != OOD_FREEZE_SHA:
        raise RuntimeError('Frozen omitted-class rules changed')
    ood = json.loads(ood_path.read_text())
    if sha(BASE / 'reference_validation' / 'metadata' / 'ood_references_v1.tsv') != ood['source_catalog_sha256']:
        raise RuntimeError('Omitted-class reference catalogue changed')

    for name in ('CODE_RELEASE_MANIFEST.json', 'REFERENCE_RELEASE_MANIFEST.json'):
        p = BASE / 'reference_validation' / name
        if p.exists():
            records.append(verify_manifest(p.parent, p))
    acquisition_gate = json.loads((BASE / 'qa' / 'TARGET_ACQUISITION_GATE.json').read_text())
    if sha(BASE / 'data' / 'combined_target_regions_v3.bed') != BED_SHA or acquisition_gate['bed_sha256'] != BED_SHA:
        raise RuntimeError('Fixed target BED changed')
    verify_entries(BASE, acquisition_gate['source_beds'])
    pins = {
        'reference_lattice_sha256': 'reference_validation/validation_v3/markers_final_v3_cpg_lattice.tsv',
        'reference_model_sha256': 'reference_validation/validation_v3/mean_reference_model_v3.npz',
        'biological_freeze_sha256': 'aa_design/BIOLOGICAL_PANEL_FREEZE.json',
        'study_plan_sha256': 'aa_design/STUDY_PLAN.md',
        'source_metadata_sha256': 'data/track_manifest.tsv',
    }
    for key, relative in pins.items():
        if sha(BASE / relative) != acquisition_gate[key]:
            raise RuntimeError('Acquisition-gate dependency changed: ' + relative)
    measurement = json.loads((BASE / 'qa' / 'target_measurement' / 'full_cohort_v3' / 'TARGET_MEASUREMENT_QA.json').read_text())
    if measurement['status'] != 'PASS' or not measurement['no_acquisition_or_outcome_read']:
        raise RuntimeError('Canonical independent measurement QC is not accepted')
    verify_entries(BASE, measurement['input_hashes'])
    result = {'component_manifests': records, 'omitted_class_freeze_sha256': OOD_FREEZE_SHA,
              'canonical_measurement_input_files': len(measurement['input_hashes']),
              'target_BED_sha256': BED_SHA}
    final = BASE / 'OUTPUT_MANIFEST.json'
    result['final_phase_manifest_present'] = final.exists()
    if final.exists():
        result['final_phase_manifest'] = verify_manifest(BASE, final)
    return result


def command(argv, out, name, commands):
    args = [str(x) for x in argv]
    item = {'name': name, 'argv': args, 'started_utc': utc()}
    commands.append(item)
    write_json(out / 'commands.json', commands)
    print('Starting ' + name, flush=True)
    with (out / (name + '.log')).open('w', encoding='utf-8') as log:
        p = subprocess.Popen(args, cwd=BASE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             text=True, encoding='utf-8', errors='replace')
        for line in p.stdout:
            log.write(line); log.flush()
            print(line, end='', flush=True)
        code = p.wait()
    item.update(returncode=code, completed_utc=utc())
    write_json(out / 'commands.json', commands)
    if code:
        raise RuntimeError(name + ' failed with exit ' + str(code))


def replay_metadata(out, commands):
    target = out / 'metadata'
    command([sys.executable, BASE / 'code' / 'prepare_metadata.py', '--output', target.relative_to(BASE)],
            out, 'metadata_reconstruction', commands)

    import pandas as pd
    proof = []
    for name in ('track_manifest.tsv', 'clinical_metadata.tsv'):
        new = pd.read_csv(target / name, sep='\t')
        saved = pd.read_csv(BASE / 'data' / name, sep='\t')
        pd.testing.assert_frame_equal(new, saved, check_exact=False, rtol=1e-14, atol=1e-14)
        proof.append({'name': name, 'rows': len(new), 'replayed_sha256': sha(target / name),
                      'saved_sha256': sha(BASE / 'data' / name), 'values_equal': True})
    result = {'status': 'PASS', 'functional_columns_selected': False, 'tables': proof}
    write_json(out / 'metadata_comparison.json', result)
    return result


def compare_measurement(replay):
    names = ['track_manifest_used.tsv', 'coupling_qc.tsv', 'region_values.tsv', 'independent_decoder_comparisons.tsv']
    original_records = {p.name for p in (CANONICAL / 'records').glob('*.tsv.gz')}
    replay_records = {p.name for p in (replay / 'records').glob('*.tsv.gz')}
    if original_records != replay_records or len(original_records) != 152:
        raise RuntimeError('Canonical/replay record file sets differ')
    names += ['records/' + name for name in sorted(original_records)]
    proof = []
    for name in names:
        original, new = sha(CANONICAL / name), sha(replay / name)
        if original != new:
            raise RuntimeError('Numeric replay differs: ' + name)
        proof.append({'path': name, 'sha256': original})
    summary = json.loads((replay / 'acquisition_summary.json').read_text())
    if summary['status'] != 'PASS' or summary['new_network_bytes_this_run'] != 0 or not summary['offline']:
        raise RuntimeError('Replay did not pass offline with zero new network bytes')
    return {'status': 'PASS', 'byte_identical_numeric_artifacts': len(proof), 'artifacts': proof,
            'new_network_bytes': 0, 'timestamped_and_path_specific_reports_compared_by_QC_not_bytes': True}


def compare_tables(original, replay, keys):
    """Compare identities/statuses exactly and numeric results with tight tolerance."""
    import numpy as np
    import pandas as pd
    a, b = pd.read_csv(original, sep='\t'), pd.read_csv(replay, sep='\t')
    if set(a.columns) != set(b.columns) or not set(keys).issubset(a.columns):
        raise RuntimeError('Table schema/key mismatch: ' + original.name)
    if a.duplicated(keys).any() or b.duplicated(keys).any():
        raise RuntimeError('Duplicate replay comparison keys: ' + original.name)
    a = a.sort_values(keys).reset_index(drop=True)
    b = b[a.columns].sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(a[keys], b[keys], check_dtype=False, check_exact=True)
    pd.testing.assert_frame_equal(a, b, check_dtype=False, check_exact=False, rtol=RTOL, atol=ATOL)
    maximum = 0.0
    for col in a:
        if pd.api.types.is_numeric_dtype(a[col]) and pd.api.types.is_numeric_dtype(b[col]):
            x, y = a[col].to_numpy(float), b[col].to_numpy(float)
            delta = np.abs(x-y); delta = delta[np.isfinite(delta)]
            maximum = max(maximum, float(delta.max(initial=0)))
    return {'file': original.name, 'keys': keys, 'rows': len(a), 'columns': len(a.columns),
            'maximum_absolute_numeric_difference': maximum, 'rtol': RTOL, 'atol': ATOL}


def compare_npz(original, replay):
    import numpy as np
    rows = []
    with np.load(original, allow_pickle=False) as za, np.load(replay, allow_pickle=False) as zb:
        if set(za.files) != set(zb.files):
            raise RuntimeError('NPZ field mismatch: ' + original.name)
        for key in sorted(za.files):
            a, b = za[key], zb[key]
            if a.shape != b.shape:
                raise RuntimeError('NPZ shape mismatch: ' + original.name + '/' + key)
            maximum = 0.0
            if a.dtype.kind in 'fc' and b.dtype.kind in 'fc':
                np.testing.assert_allclose(a, b, rtol=RTOL, atol=ATOL, equal_nan=True)
                delta = np.abs(a-b); delta = delta[np.isfinite(delta)]
                maximum = float(delta.max(initial=0))
            elif not np.array_equal(a, b):
                raise RuntimeError('NPZ identity/integer mismatch: ' + original.name + '/' + key)
            rows.append({'array': key, 'shape': list(a.shape), 'maximum_absolute_difference': maximum})
    return {'file': original.name, 'arrays': rows, 'rtol': RTOL, 'atol': ATOL,
            'identity_arrays_and_order_compared_exactly': True}


def compare_json_values(a, b, trail='root'):
    """Compare scientific transport decisions, excluding only input hash pointers."""
    import math
    if isinstance(a, dict) and isinstance(b, dict):
        ignored = {'input_point_results_sha256'}
        if set(a)-ignored != set(b)-ignored:
            raise RuntimeError('JSON key mismatch: ' + trail)
        for k in set(a)-ignored:
            compare_json_values(a[k], b[k], trail+'/'+k)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            raise RuntimeError('JSON list mismatch: ' + trail)
        for i, (x, y) in enumerate(zip(a, b)):
            compare_json_values(x, y, trail+'/'+str(i))
    elif isinstance(a, (float, int)) and not isinstance(a, bool) and isinstance(b, (float, int)) and not isinstance(b, bool):
        if not math.isclose(a, b, rel_tol=RTOL, abs_tol=ATOL):
            raise RuntimeError('JSON numeric mismatch: ' + trail)
    elif a != b:
        raise RuntimeError('JSON value mismatch: ' + trail)


def exposure_table_keys(name):
    if name == 'conditional_pure_S_bounds.tsv': return ['donor', 'scenario']
    if name == 'donor_equal_class_regional_centroids.tsv': return ['class']
    if name in ('NATIVE_BIOLOGICAL_QA.tsv', 'preparation_metadata.tsv'): return ['prep_id']
    if name.endswith('_common_CpG_mask.tsv'): return ['region_id', 'c_start0']
    if name.endswith('_all64_region_attrition.tsv') or name.endswith('_matched_region_reference.tsv'): return ['region_id']
    if name.endswith('_target_regional_means.tsv') or name == 'regional_projection_components.tsv': return ['donor', 'region_id']
    if name.endswith('_scores.tsv') or name == 'exposures.tsv': return ['donor']
    raise RuntimeError('Unspecified exposure table comparison keys: ' + name)


def replay_analysis(native, out, name, commands):
    ref = BASE / 'reference_validation' / ('replay_' + name)
    exp = BASE / 'exposure_measurement' / ('replay_' + name)
    analysis = BASE / 'aa_analysis' / ('replay_' + name)
    if sha(ORIGINAL_GATE) != ORIGINAL_GATE_SHA or sha(ORIGINAL_CONFIG) != ORIGINAL_CONFIG_SHA:
        raise RuntimeError('The original accepted proxy21 gate or measurement freeze changed')
    original_config = json.loads(ORIGINAL_CONFIG.read_text())
    original_gate = json.loads(ORIGINAL_GATE.read_text())
    if (original_config['analysis_branch'] != 'validated_proxy' or original_gate['analysis_branch'] != 'validated_proxy'
            or original_gate['protocol_scope'] != 'pooled_validated'
            or original_config['cohort_donors'] != original_gate['cohort_donors']
            or len(original_gate['cohort_donors']) != 21):
        raise RuntimeError('The fixed accepted proxy21 branch/cohort changed')
    accepted = {'schema_version': 'AA_MODEL_GATE_V1', 'status': 'ACCEPTED_FOR_FROZEN_AA_ASSOCIATION',
                'approved_by': '/root', 'root_authorized': True, 'biological_regions_frozen': True,
                'target_measurement_qc_accepted': True, 'cohort_frozen_before_outcome_read': True,
                'purity_validation_accepted': True}
    for key, value in accepted.items():
        if original_gate.get(key) != value:
            raise RuntimeError('Original proxy21 gate is unaccepted: ' + key)
    for item in list(original_gate['inputs'].values()) + list(original_gate.get('evidence', {}).values()):
        p = Path(item['path']).resolve()
        if not p.is_relative_to(BASE.parent.resolve()) or sha(p) != item['sha256']:
            raise RuntimeError('Original gate input/evidence changed: ' + str(p))
    for item in original_config['inputs'].values():
        p = Path(item['path']).resolve()
        if not p.is_relative_to(BASE.resolve()) or sha(p) != item['sha256']:
            raise RuntimeError('Original measurement config input changed: ' + str(p))
    if (Path(original_config['native_acquisition_path']).resolve() != CANONICAL.resolve()
            or original_config['native_summary_sha256'] != sha(CANONICAL/'acquisition_summary.json')):
        raise RuntimeError('Original acquisition source/summary changed')
    command([sys.executable, BASE/'reference_validation/code/infer_targets.py', '--input', native.relative_to(BASE),
             '--output', ref.relative_to(BASE/'reference_validation')], out, 'marker_inference', commands)
    command([sys.executable, BASE/'reference_validation/code/qa_target_inference.py', '--folder', ref.name],
            out, 'independent_marker_inference_QC', commands)
    command([sys.executable, BASE/'reference_validation/code/evaluate_transport_gate.py', '--folder', ref.name],
            out, 'frozen_transport_comparison', commands)
    inference = {'point_table': compare_tables(ORIGINAL_INFERENCE/'preparation_inference_v3.tsv', ref/'preparation_inference_v3.tsv', ['prep_id']),
                 'arrays': [compare_npz(ORIGINAL_INFERENCE/f, ref/f) for f in
                            ('bootstrap_coefficients_v3.npz', 'shared_bootstrap_definitions_v3.npz', 'marker_input_arrays_v3.npz')]}
    compare_json_values(json.loads((ORIGINAL_INFERENCE/'TRANSPORT_GATE_RESULT.json').read_text()),
                        json.loads((ref/'TRANSPORT_GATE_RESULT.json').read_text()))
    inference['frozen_transport_decisions_equal'] = True

    config = json.loads(json.dumps(original_config))
    config['native_acquisition_path'] = str(native)
    config['native_summary_sha256'] = sha(native/'acquisition_summary.json')
    for key, file in [('point_coefficients', 'preparation_inference_v3.tsv'),
                      ('bootstrap_coefficients', 'bootstrap_coefficients_v3.npz'),
                      ('shared_bootstrap_definitions', 'shared_bootstrap_definitions_v3.npz')]:
        config['inputs'][key] = {'path': str(ref/file), 'sha256': sha(ref/file)}
    config_path = out / 'REPLAY_MEASUREMENT_CONFIG.json'
    write_json(config_path, config)
    command([sys.executable, BASE/'exposure_measurement/run_exposure.py', '--config', config_path, '--output', exp],
            out, 'same_cohort_exposure_replay', commands)
    exposure_report = json.loads((exp/'EXPOSURE_REPORT.json').read_text())
    if exposure_report['status'] != 'PASS_OUTCOME_FREE_MEASUREMENT_REQUIRES_ROOT_MODEL_GATE':
        raise RuntimeError('Replayed exposure measurement failed')
    files = sorted(p.name for p in ORIGINAL_EXPOSURE.glob('*.tsv'))
    if files != sorted(p.name for p in exp.glob('*.tsv')):
        raise RuntimeError('Exposure replay table file set changed')
    exposure = {'tables': [compare_tables(ORIGINAL_EXPOSURE/f, exp/f, exposure_table_keys(f)) for f in files],
                'draw_arrays': compare_npz(ORIGINAL_EXPOSURE/'conditional_composition_draws.npz', exp/'conditional_composition_draws.npz')}

    gate = json.loads(json.dumps(original_gate))
    gate['inputs']['exposures'] = {'path': str(exp/'exposures.tsv'), 'sha256': sha(exp/'exposures.tsv')}
    gate['inputs']['purity_draws'] = {'path': str(exp/'conditional_composition_draws.npz'), 'sha256': sha(exp/'conditional_composition_draws.npz')}
    gate.update(replay_only=True, original_gate_sha256=sha(ORIGINAL_GATE), original_gate_path=str(ORIGINAL_GATE))
    gate_path = out / 'MODEL_GATE.json'
    write_json(gate_path, gate)
    command([sys.executable, BASE/'aa_analysis/conditional_aa.py', '--gate', gate_path, '--output', analysis],
            out, 'accepted_proxy21_model_replay', commands)
    model_keys = {'fixed_models.tsv': ['analysis'], 'leave_one_donor_out.tsv': ['omitted_donor'],
                  'whole_donor_bootstrap.tsv': ['replicate'], 'conditional_purity_draw_models.tsv': ['model', 'draw']}
    actual_files = {p.name for p in ORIGINAL_ANALYSIS.glob('*.tsv')}
    if actual_files != set(model_keys) or {p.name for p in analysis.glob('*.tsv')} != actual_files:
        raise RuntimeError('Frozen model output table set changed')
    models = [compare_tables(ORIGINAL_ANALYSIS/f, analysis/f, keys) for f, keys in model_keys.items()]
    return {'status': 'PASS', 'original_gate_sha256': sha(ORIGINAL_GATE), 'original_config_sha256': sha(ORIGINAL_CONFIG),
            'same_frozen_cohort_and_branch': True, 'new_scientific_authorization': False,
            'native_source': str(native.relative_to(BASE)), 'inference': inference, 'exposure': exposure,
            'models': models, 'replay_gate': str(gate_path.relative_to(BASE))}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('mode', choices=['verify', 'replay-measurement', 'replay-analysis', 'replay-all'])
    ap.add_argument('--run-id', type=run_id,
                    default='run_' + datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'),
                    help='Safe identifier only; all source and output directories are fixed by the wrapper')
    args = ap.parse_args()
    name = args.run_id
    out = RUN_ROOT / name
    replay = BASE / 'results' / ('replay_' + name)
    qa_replay = BASE / 'qa' / 'target_measurement' / ('replay_' + name)
    extra = [BASE/folder/('replay_'+name) for folder in ('reference_validation', 'exposure_measurement', 'aa_analysis')]
    for p in (out, replay, qa_replay, *extra):
        if not p.resolve().is_relative_to(BASE.resolve()):
            raise RuntimeError('Output resolves outside this phase: ' + str(p))
        if p.exists():
            raise RuntimeError('Fresh output required; refusing existing path: ' + str(p))
    RUN_ROOT.mkdir(parents=True, exist_ok=True)
    lock = RUN_ROOT / '.wrapper.lock'
    try:
        fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        raise RuntimeError('Existing wrapper lock; inspect recorded PID before clearing: ' + str(lock))
    try:
        with os.fdopen(fd, 'w') as f:
            json.dump({'pid': os.getpid(), 'run_id': name, 'mode': args.mode, 'created_utc': utc()}, f)
        out.mkdir()
        commands = []
        record = {'status': 'RUNNING', 'mode': args.mode, 'run_id': name, 'started_utc': utc(),
                  'python': sys.executable, 'python_optimized': False,
                  'wrapper_sha256': sha(Path(__file__)), 'network_enabled': False,
                  'functional_columns_selected': False, 'models_rerun': False}
        write_json(out / 'PIPELINE_RUN.json', record)
        try:
            record['protection_before'] = guard()
            record['scientific_dependencies'] = verify_scientific_dependencies()
            record['metadata_replay'] = replay_metadata(out, commands)
            if args.mode in ('replay-measurement', 'replay-all'):
                command([sys.executable, BASE / 'code' / 'extract_regions.py',
                         '--bed', 'data/combined_target_regions_v3.bed', '--bed-sha256', BED_SHA,
                         '--label', 'replay_' + name, '--output', replay.relative_to(BASE),
                         '--offline', '--workers', '4', '--batch-prefetch'], out, 'offline_extraction', commands)
                command([sys.executable, BASE / 'qa' / 'target_measurement' / 'check_target_measurements.py',
                         '--result', replay.relative_to(BASE), '--output', 'replay_' + name],
                        out, 'independent_measurement_QC', commands)
                record['measurement_replay'] = compare_measurement(replay)
            if args.mode in ('replay-analysis', 'replay-all'):
                record['models_rerun'] = True
                record['functional_columns_selected'] = True
                record['analysis_replay'] = replay_analysis(replay if args.mode == 'replay-all' else CANONICAL,
                                                            out, name, commands)
            if args.mode != 'verify':
                record['protection_after'] = guard()
            record['status'] = 'PASS'
            record['completed_utc'] = utc()
            write_json(out / 'PIPELINE_RUN.json', record)
            print(json.dumps({'status': 'PASS', 'mode': args.mode, 'proof': str(out / 'PIPELINE_RUN.json'),
                              'final_phase_manifest_present': record['scientific_dependencies']['final_phase_manifest_present']}, indent=2))
        except BaseException as e:
            record.update(status='FAIL', completed_utc=utc(), reason=str(e), traceback=traceback.format_exc())
            write_json(out / 'PIPELINE_RUN.json', record)
            raise
    finally:
        lock.unlink()


if __name__ == '__main__':
    main()
