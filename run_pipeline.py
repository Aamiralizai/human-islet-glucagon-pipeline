"""Verify, reproduce, or assemble figures for the human-islet glucagon analysis."""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time

from release_inputs import load_input_manifest, private_file

ROOT = Path(__file__).resolve().parent
RETAINED = [
    'observed_physiology.py', 'molecular_programme.py',
    'shared_output_and_hormones.py', 'clinical_corrections.py',
    'construction_null.py', 'controlled_benchmark.py',
    'censoring_corrections.py', 'positive_log_sensitivity.py',
    'prediction_correction.py', 'build_figures.py', 'revision_figures.py',
]


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def within(path, parent):
    path, parent = Path(path).resolve(), Path(parent).resolve()
    return path == parent or parent in path.parents


def validate_locations(source, evidence, output, reference=None):
    locations = {'source': source, 'evidence': evidence, 'output': output}
    if reference is not None:
        locations['reference'] = reference
    for label, path in locations.items():
        if within(path, ROOT) or within(ROOT, path):
            raise ValueError(f'{label} must be outside the GitHub repository: {path}')
    for label, path in [('source', source), ('evidence', evidence)]:
        if within(path, output) or within(output, path):
            raise ValueError(f'Output and {label} locations must be separate, disjoint directories')
    if reference is not None and (within(reference, output) or within(output, reference)):
        raise ValueError('Output and reference locations must be separate, disjoint directories')


def check_inputs(source, evidence, manifest_path=None):
    manifest = load_input_manifest(manifest_path or evidence.parent / 'scientific_inputs_private.json')
    checks = []
    for group, base in [('source', source), ('evidence', evidence)]:
        for item in manifest[group]:
            path = (base / item['path']).resolve()
            if not within(path, base):
                raise ValueError(f'Input manifest path escapes its declared root: {item["path"]}')
            present = path.is_file()
            actual = digest(path) if present else None
            checks.append(dict(group=group, path=item['path'], present=present,
                               expected_sha256=item['sha256'], actual_sha256=actual,
                               passed=present and path.stat().st_size == item['bytes']
                               and actual == item['sha256']))
    return dict(source_count=len(manifest['source']), evidence_count=len(manifest['evidence']),
                all_passed=all(x['passed'] for x in checks), checks=checks)


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, default=str) + '\n', encoding='utf-8')


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] in ('verify', 'assemble-figures'):
        from run_focused_r5 import main as run_artifact_command
        return run_artifact_command(argv)
    if argv and argv[0] == 'reproduce':
        argv = argv[1:]
    ap = argparse.ArgumentParser(
        description=__doc__,
        epilog="Other commands: verify --help; assemble-figures --help. Use reproduce for the options above.",
    )
    ap.add_argument('--source-root', type=Path, help='Locally supplied source tree, outside this repository')
    ap.add_argument('--evidence-root', type=Path, help='45 frozen evidence fixtures, outside this repository')
    ap.add_argument('--output-dir', type=Path, help='New analysis output directory, outside this repository')
    ap.add_argument('--reference-results', type=Path, help='Optional full audited r4 result root, outside this repository')
    ap.add_argument('--resume', action='store_true', help='Resume completed stages when code and inputs still match')
    ap.add_argument('--check-inputs', action='store_true', help='Verify 198 source and 45 evidence files, then stop')
    ap.add_argument('--list-stages', action='store_true', help='List scientific stages without requiring data')
    ap.add_argument('--input-manifest', type=Path, help='Authorized complete input inventory outside the repository')
    ap.add_argument('--donor-roles', type=Path, help='Authorized donor selection configuration outside the repository')
    args = ap.parse_args(argv)
    if args.list_stages:
        print('\n'.join(RETAINED + ['analyse_humanislets.py', 'reconcile_audits.py',
                                    'build_publication_figures.py', 'verify_results.py']))
        return 0
    if any(getattr(args, key) is None for key in ['source_root', 'evidence_root', 'output_dir']):
        ap.error('--source-root, --evidence-root and --output-dir are required unless --list-stages is used')
    source, evidence, output = (args.source_root.resolve(), args.evidence_root.resolve(), args.output_dir.resolve())
    reference = args.reference_results.resolve() if args.reference_results else None
    try:
        validate_locations(source, evidence, output, reference)
    except ValueError as exc:
        ap.error(str(exc))
    if output.exists() and not args.resume and not args.check_inputs:
        existing = [p for p in output.iterdir() if p.name != 'inputs_verified.json']
        if existing:
            ap.error('Output directory is not empty. Choose a fresh directory or use --resume.')
    output.mkdir(parents=True, exist_ok=True)
    manifest_path = private_file(args.input_manifest or evidence.parent / 'scientific_inputs_private.json')
    checked = check_inputs(source, evidence, manifest_path)
    write_json(output / 'inputs_verified.json', checked)
    if not checked['all_passed']:
        failed = [f'{r["group"]}/{r["path"]}' for r in checked['checks'] if not r['passed']]
        print(f'Input verification failed for {len(failed)} file(s). See inputs_verified.json.', file=sys.stderr)
        for name in failed[:12]:
            print(name, file=sys.stderr)
        return 2
    print('Verified 198 source inputs and 45 evidence fixtures.', flush=True)
    if args.check_inputs:
        return 0
    (output / 'logs').mkdir(exist_ok=True)
    retained = output / 'retained_analyses'
    workspace = retained / 'evidence'
    workspace.mkdir(parents=True, exist_ok=True)

    manifest = load_input_manifest(manifest_path or evidence.parent / 'scientific_inputs_private.json')
    if not args.resume:
        for item in manifest['evidence']:
            target = workspace / item['path']
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(evidence / item['path'], target)
    versions = {}
    for name in ['numpy', 'pandas', 'scipy', 'statsmodels', 'matplotlib', 'openpyxl']:
        versions[name] = importlib.metadata.version(name)
    write_json(output / 'environment.json', dict(python=sys.version, executable=sys.executable,
               platform=platform.platform(), packages=versions))
    signature_files = sorted((ROOT / 'code').rglob('*.py')) + sorted((ROOT / 'scripts').glob('*.py'))
    roles = private_file(args.donor_roles or manifest_path.with_name('donor_roles.json'))
    signature_files += [ROOT / 'release_inputs.py', ROOT / 'run_pipeline.py', ROOT / 'manifests/scientific_inputs.json',
                        ROOT / 'manifests/expected_outputs.json', ROOT / 'plans/Analysis_plan.txt',
                        ROOT / 'plans/Analysis_plan_lock.json']
    signature = hashlib.sha256(json.dumps(dict(code={p.relative_to(ROOT).as_posix(): digest(p)
                               for p in signature_files}, source=str(source), evidence=str(evidence),
                               reference=str(reference), software=versions, python=sys.version,
                               private_roles_sha256=digest(roles),
                               private_manifest_sha256=digest(manifest_path)),
                               sort_keys=True).encode()).hexdigest()
    state_path = output / 'pipeline_state.json'
    old = json.loads(state_path.read_text()) if args.resume and state_path.exists() else {}
    can_resume = old.get('signature') == signature
    if args.resume and not can_resume:
        for item in manifest['evidence']:
            shutil.copyfile(evidence / item['path'], workspace / item['path'])
    state = dict(signature=signature, stages=[])
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', OPENBLAS_NUM_THREADS='1',
               OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', MPLBACKEND='Agg',
               GLUCAGON_PRIVATE_ROLES=str(roles))
    jobs = []
    for name in RETAINED:
        command = [sys.executable, '-u', str(ROOT / 'code/retained' / name),
                   '--source-root', str(source), '--output-dir', str(retained),
                   '--evidence-dir', str(workspace)]
        if name == 'controlled_benchmark.py':
            command += ['--reps', '500']
        jobs.append((name, command))
    jobs += [
        ('analyse_humanislets.py', [sys.executable, '-u', str(ROOT / 'code/analyse_humanislets.py'),
          '--source-root', str(source), '--output-dir', str(output / 'analysis/humanislets'),
          '--plan-file', str(ROOT / 'plans/Analysis_plan.txt')]),
        ('reconcile_audits.py', [sys.executable, '-u', str(ROOT / 'code/reconcile_audits.py'),
          '--source-root', str(source), '--output-dir', str(output / 'audit')]),
        ('build_publication_figures.py', [sys.executable, '-u', str(ROOT / 'code/build_publication_figures.py'),
          '--source-root', str(source), '--results-dir', str(output),
          '--output-dir', str(output / 'publication_figures')]),
        ('verify_results.py', [sys.executable, '-u', str(ROOT / 'scripts/verify_results.py'),
          '--source-root', str(source), '--output-dir', str(output), '--require-publication-figures']
          + (['--reference-results', str(reference)] if reference else [])),
    ]
    for index, (name, command) in enumerate(jobs, 1):
        previous = next((r for r in old.get('stages', []) if r['stage'] == name), None)
        if can_resume and previous and previous.get('returncode') == 0 and name != 'verify_results.py':
            state['stages'].append(dict(previous, resumed=True))
            write_json(state_path, state)
            print(f'[{index}/{len(jobs)}] Reused {name}', flush=True)
            continue
        can_resume = False
        print(f'[{index}/{len(jobs)}] Running {name}', flush=True)
        started = time.monotonic()
        with (output / 'logs' / (name + '.log')).open('w', encoding='utf-8') as log:
            process = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, env=env)
        state['stages'].append(dict(stage=name, returncode=process.returncode,
                                   elapsed_seconds=round(time.monotonic() - started, 3), resumed=False))
        write_json(state_path, state)
        if process.returncode:
            print(f'Stage failed: {name}. See logs/{name}.log.', file=sys.stderr)
            return process.returncode
    unchanged = check_inputs(source, evidence, manifest_path)
    write_json(output / 'inputs_after_run.json', unchanged)
    if not unchanged['all_passed']:
        raise RuntimeError('A declared source or evidence input changed during execution')
    outputs = [dict(path=p.relative_to(output).as_posix(), bytes=p.stat().st_size, sha256=digest(p))
               for p in sorted(output.rglob('*')) if p.is_file() and p.name != 'output_manifest.json']
    write_json(output / 'output_manifest.json', dict(input_files_unchanged=True, files=outputs))
    print('Scientific pipeline completed. See verification_results.json and output_manifest.json.', flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
