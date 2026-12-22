"""Verify frozen public physiology analyses; recompute only when explicit.

Default execution uses the standard library only and writes no files.
"""
from pathlib import Path
from datetime import datetime, timezone
import argparse
import csv
import hashlib
import importlib.metadata
import json
import math
import platform
import subprocess
import sys

BASE = Path(__file__).resolve().parent
PROJECT = BASE.parent
MANIFEST = BASE/'OUTPUT_MANIFEST.json'
EXPECTED_PLAN = '75b188dac49e3ed179ec2a8480595d9ff4d6e1b0cbe47337e199a35b298a0ce6'
STAGES = ['code/analysis1_reserve.py', 'code/analysis2_coupling.py',
          'code/analysis2_coverage_audit.py', 'code/summarize_results.py',
          'code/build_figures.py', 'code/build_report.py']
FIRST_MARKERS = ['qa/analysis1_first_execution.json', 'qa/analysis2_first_execution.json']


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def within(path, root=BASE):
    """Resolve manifest paths, rejecting paths that leave their declared root."""
    root = Path(root).resolve()
    target = (root/str(path).replace('\\', '/')).resolve()
    if target != root and root not in target.parents:
        raise ValueError(f'Unexpected manifest path outside declared root: {path}')
    return target


def scientific_environment():
    recorded = read_json(BASE/'qa/environment.json')
    current = {}
    mismatches = []
    expected_python = recorded['version'].split()[0]
    if platform.python_version() != expected_python:
        mismatches.append(f'Python expected {expected_python}, found {platform.python_version()}')
    for package, expected in recorded['packages'].items():
        try:
            actual = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            actual = 'not installed'
        current[package] = actual
        if actual != expected:
            mismatches.append(f'{package} expected {expected}, found {actual}')
    return {'recorded_python': recorded['python'], 'current_python': sys.executable,
            'recorded_python_version': expected_python, 'current_python_version': platform.python_version(),
            'packages': current, 'matches_recorded_environment': not mismatches,
            'mismatches': mismatches,
            'policy': 'Reported for default verification; exact recorded versions required for explicit recomputation.'}


def same_number(observed, expected):
    return math.isfinite(float(observed)) and math.isclose(float(observed), float(expected), rel_tol=1e-9, abs_tol=1e-9)


def verify_reviewed_values():
    path = BASE/'qa/reviewed_model_values.json'
    if not path.exists():
        return {'checked': False, 'models_checked': 0, 'failures': []}
    doc = read_json(path)
    models = doc if isinstance(doc, list) else doc['models']
    failures = []
    cache = {}
    for rec in models:
        name = rec['path']
        if name not in cache:
            p = within(name)
            if not p.is_file():
                failures.append(f'Reviewed model table missing: {name}')
                cache[name] = []
            else:
                with p.open(encoding='utf-8-sig', newline='') as stream:
                    cache[name] = list(csv.DictReader(stream, delimiter='\t'))
        matching = [row for row in cache[name] if row.get('model_id') == rec['model_id']]
        if len(matching) != 1:
            failures.append(f'Reviewed model identity missing/ambiguous: {name}, {rec["model_id"]}')
            continue
        for key, expected in rec['values'].items():
            try:
                equal = same_number(matching[0][key], expected)
            except (KeyError, TypeError, ValueError):
                equal = False
            if not equal:
                failures.append(f'Reviewed model differs: {rec["model_id"]}, {key}')
    return {'checked': True, 'models_checked': len(models), 'relative_tolerance': 1e-9,
            'absolute_tolerance': 1e-9, 'failures': failures}


def artifact_inventory():
    return {p.relative_to(BASE).as_posix(): p for p in BASE.rglob('*')
            if p.is_file() and p != MANIFEST and '__pycache__' not in p.parts}


def verify(standalone=False, include_output_manifest=True):
    failures = []
    hashed = {}
    checked_locks = []
    def check(path, expected, size=None, label='file'):
        path = Path(path)
        if not path.is_file():
            failures.append(f'{label}: missing {path}')
            return
        key = str(path.resolve())
        if key not in hashed:
            hashed[key] = {'sha256': sha256(path), 'bytes': path.stat().st_size}
        actual = hashed[key]
        if actual['sha256'] != expected:
            failures.append(f'{label}: SHA256 mismatch {path}')
        if size is not None and actual['bytes'] != int(size):
            failures.append(f'{label}: size mismatch {path}')
    sources = read_json(BASE/'data/source_manifest.json')['files']
    if len(sources) != 10:
        failures.append(f'Expected10 fixed source caches, found {len(sources)}')
    for rec in sources:
        check(within(rec['path']), rec['sha256'], rec['bytes'], 'frozen_source')
    lock = read_json(BASE/'plans/Analysis_plan_lock.json')
    if lock['sha256'] != EXPECTED_PLAN:
        failures.append('Plan lock differs from the reviewed frozen plan hash.')
    check(within(lock['path']), EXPECTED_PLAN, label='frozen_plan')
    protected = read_json(BASE/'qa/protected_r4_baseline.json')['files']
    if len(protected) != 132:
        failures.append(f'Expected132 protected r4 records, found {len(protected)}')
    if not standalone:
        for rec in protected:
            check(within(rec['path'], PROJECT), rec['sha256'], rec['bytes'], 'protected_r4')
    for name in ['qa/code_lock.json', 'qa/features_lock.json']:
        path = BASE/name
        if path.exists():
            entries = read_json(path)['files']
            for rec in entries:
                check(within(rec['path']), rec['sha256'], rec.get('bytes'), name)
            checked_locks.append({'path': name, 'files': len(entries)})
    reviewed = verify_reviewed_values()
    failures.extend(reviewed['failures'])
    manifest_checked = False
    if include_output_manifest and MANIFEST.exists():
        manifest_checked = True
        files = read_json(MANIFEST)['files']
        for rec in files:
            check(within(rec['path']), rec['sha256'], rec['bytes'], 'output_manifest')
        expected_names = {str(rec['path']).replace('\\', '/') for rec in files}
        actual_names = set(artifact_inventory())
        extra = sorted(actual_names-expected_names)
        missing = sorted(expected_names-actual_names)
        if extra:
            failures.append(f'Output manifest lacks {len(extra)} current artifact(s): {extra[:8]}')
        if missing:
            failures.append(f'Output manifest contains {len(missing)} absent artifact(s): {missing[:8]}')
    return {'verification_passed': not failures, 'standalone_mode': bool(standalone),
            'frozen_source_files_checked': len(sources),
            'protected_r4_files_checked': 0 if standalone else len(protected),
            'protected_r4_check_skipped': bool(standalone),
            'code_and_feature_locks_checked': checked_locks,
            'reviewed_numerical_values': reviewed,
            'output_manifest_checked': manifest_checked,
            'unique_files_hashed': len(hashed), 'failures': failures}


def recompute(standalone=False):
    environment = scientific_environment()
    if not environment['matches_recorded_environment']:
        raise RuntimeError('Recomputation requires recorded versions: '+ '; '.join(environment['mismatches']))
    for name in STAGES:
        if not within(name).is_file():
            raise FileNotFoundError(f'Required fixed pipeline stage missing: {name}')
    first_before = {name: sha256(BASE/name) for name in FIRST_MARKERS if (BASE/name).is_file()}
    completed = []
    for name in STAGES:
        print(f'Running fixed cached stage: {name}', flush=True)
        subprocess.run([sys.executable, str(BASE/name)], cwd=BASE, check=True)
        completed.append(name)
    for name, digest in first_before.items():
        if sha256(BASE/name) != digest:
            raise RuntimeError(f'First-execution historical marker changed during replay: {name}')
    post = verify(standalone=standalone, include_output_manifest=False)
    if not post['verification_passed']:
        raise RuntimeError('Post-replay input/code/feature/numerical verification failed: '+json.dumps(post['failures']))
    output_manifest_state = {'exists': MANIFEST.exists(), 'stale_after_replay': False, 'differences': []}
    if MANIFEST.exists():
        full = verify(standalone=standalone, include_output_manifest=True)
        output_manifest_state['stale_after_replay'] = not full['verification_passed']
        output_manifest_state['differences'] = full['failures']
        output_manifest_state['note'] = 'Replay may rewrite timestamped metadata or rendered artifacts. Review the outputs before explicitly refreshing the manifest.'
    return {'completed_stages': completed, 'historical_first_execution_markers_preserved': True,
            'post_replay_frozen_checks_passed': True, 'reviewed_model_values_reproduced': post['reviewed_numerical_values'],
            'output_manifest': output_manifest_state}


def write_manifest():
    status = read_json(BASE/'Analysis_status.json')
    if status.get('completion_status') != 'complete' or status.get('final_review_passed') is not True:
        raise RuntimeError('Manifest finalization requires Analysis_status.json completion_status=complete and final_review_passed=true.')
    files = []
    for name, path in sorted(artifact_inventory().items()):
        files.append({'path': name, 'bytes': path.stat().st_size, 'sha256': sha256(path)})
    payload = {'created_utc': datetime.now(timezone.utc).isoformat(),
               'scope': 'All settled local analysis files; excludes this self-referential manifest and disposable __pycache__ files.',
               'files': files}
    MANIFEST.write_text(json.dumps(payload, indent=2)+'\n', encoding='utf-8')
    return {'path': str(MANIFEST), 'files': len(files), 'sha256': sha256(MANIFEST)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--recompute', action='store_true', help='Explicitly rerun the six fixed cached stages, including descriptive coverage QA, figures and report. Requires recorded package versions.')
    parser.add_argument('--standalone', action='store_true', help='Skip only the132 protected r4 file checks outside this analysis folder; data/code/plan/numerical/manifest checks remain.')
    parser.add_argument('--write-manifest', action='store_true', help='After final review, write OUTPUT_MANIFEST.json. Requires completed status and final review flag.')
    args = parser.parse_args()
    if args.recompute and args.write_manifest:
        parser.error('Run recomputation and manifest finalization separately so final review can occur between them.')
    result = verify(standalone=args.standalone, include_output_manifest=not args.write_manifest)
    result['environment'] = scientific_environment()
    result['default_execution_writes_files'] = False
    if not result['verification_passed']:
        print(json.dumps(result, indent=2))
        return 1
    if args.recompute:
        result['recomputation'] = recompute(standalone=args.standalone)
    if args.write_manifest:
        result['written_output_manifest'] = write_manifest()
    print(json.dumps(result, indent=2))
    return 0


if __name__=='__main__':
    try:
        raise SystemExit(main())
    except (RuntimeError, ValueError, KeyError, FileNotFoundError, subprocess.CalledProcessError) as error:
        print('Pipeline verification/replay failed: '+str(error), file=sys.stderr)
        raise SystemExit(1)
