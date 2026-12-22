"""Verify this cached exploratory extension; replay fixed statistics only on request.

Default execution uses the Python standard library, performs no downloads or
analysis, and does not change scientific files. See README.txt for scope.
"""
from pathlib import Path
from datetime import datetime, timezone
import argparse,csv,hashlib,importlib.metadata,json,math,subprocess,sys

BASE=Path(__file__).resolve().parent
PROJECT=BASE.parent
MANIFEST=BASE/'Extension_manifest.json'
EXPECTED_PRIMARY={'n':37,'beta':-0.06789067740882948,'se':0.11735226874873092,
                  'ci_low':-0.3082759028196049,'ci_high':0.1724945480019459,'p':0.5675375525669397}
SCRIPTS=['code/prepare_clinical_features.py','code/prepare_programme_and_gate.py',
         'code/analyse_programme.py','code/posthoc_QA_sensitivities.py']
FROZEN_OUTPUTS=['results/frozen_primary_clinical.tsv','results/frozen_human_programme.tsv',
                'results/frozen_score_background.tsv','results/programme_donor_features.tsv',
                'results/molecular_eligibility.tsv','results/programme_gene_measurability.tsv']

def read_json(path):return json.loads(Path(path).read_text(encoding='utf-8-sig'))
def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(1024*1024),b''):h.update(block)
    return h.hexdigest()
def local(path,base=BASE):
    path=Path(path)
    return path if path.is_absolute() else base/path
def same_numeric(value,expected):
    return math.isclose(float(value),float(expected),rel_tol=1e-9,abs_tol=1e-10)

def verify(include_artifact_manifest=True,large_source=False):
    failures=[];checked={}
    def check(path,digest,size=None,label='cached_input'):
        path=Path(path)
        if not path.is_file():failures.append(f'{label}: missing {path}');return
        key=str(path.resolve())
        if key not in checked:checked[key]={'sha256':sha(path),'bytes':path.stat().st_size}
        actual=checked[key]
        if actual['sha256']!=digest:failures.append(f'{label}: SHA256 mismatch {path}')
        if size is not None and actual['bytes']!=int(size):failures.append(f'{label}: byte-size mismatch {path}')
    baseline=read_json(BASE/'qa/r4_baseline_hashes.json')
    for rec in baseline['files']:check(local(rec['path'],PROJECT),rec['sha256'],rec['bytes'],'protected_r4')
    lock=read_json(BASE/'qa/extension_runner_input_lock.json')
    for rec in lock['files']:check(BASE/rec['path'],rec['sha256'],rec['bytes'],'runner_frozen_input')
    for stem in ['Analysis_plan','Orthogonal_patchseq_addendum']:
        plock=read_json(BASE/'plans'/f'{stem}_lock.json')
        check(BASE/'plans'/f'{stem}.txt',plock['sha256'],label='plan_lock')
    posthoc=read_json(BASE/'qa/posthoc_QA_sensitivities.json')
    check(BASE/'plans/Posthoc_QA_sensitivities.txt',posthoc['plan_sha256'],label='posthoc_plan')
    gate=read_json(BASE/'qa/programme_measurability_gate.json')
    for rec in gate['input_hashes'].values():check(local(rec['path']),rec['sha256'])
    orth=read_json(BASE/'orthogonal_analysis/qa/measurement_gate.json')
    for rec in orth['input_hashes'].values():check(local(rec['path']),rec['sha256'])
    for name in ['file_manifest.json','cell_reliability_file_manifest.json']:
        data=read_json(BASE/'hpap_preflight'/name)
        for rec in data['outputs']:check(BASE/'hpap_preflight'/rec['file'],rec['sha256'],rec['bytes'],'frozen_R_cache')



    rel=read_json(BASE/'hpap_preflight/cell_reliability_summary.json')
    for key,rec in rel['frozen_input_hashes'].items():
        if key!='gate':check(local(rec['path']),rec['sha256'],label='reliability_frozen_input')
    for rec in read_json(BASE/'external_signature/source_file_checksums.json'):
        check(BASE/'external_signature/downloads'/rec['file'],rec['sha256'],rec['bytes'],'external_source')
    for rec in read_json(BASE/'validation_search/numeric_download_manifest.json')['files']:
        check(BASE/'validation_search'/rec['file'],rec['sha256'],rec['bytes'],'public_download')
    clinical=read_json(BASE/'qa/clinical_source_verification.json')
    check(local(clinical['source']),clinical['source_sha256'],label='original_r4_clinical_source')
    if large_source:
        source=read_json(BASE/'hpap_preflight/file_manifest.json')['source']
        check(local(source['path']),source['sha256'],source['bytes'],'large_original_RDS')
    summary=read_json(BASE/'results/programme_analysis_summary.json')
    if not all(same_numeric(summary['primary'][key],value) for key,value in EXPECTED_PRIMARY.items()):
        failures.append('Frozen primary numerical result differs from the reviewed reference.')
    if not gate['gate_passed']:failures.append('Saved HPAP measurement gate is not passed.')
    if orth['gene_gate_passed'] or not orth['no_new_outcome_association_fitted']:
        failures.append('Orthogonal STOP decision or no-association condition has changed.')
    manifest_checked=False
    if include_artifact_manifest and MANIFEST.exists():
        manifest_checked=True
        for rec in read_json(MANIFEST)['files']:check(BASE/rec['path'],rec['sha256'],rec['bytes'],'extension_artifact')
    return {'verification_passed':not failures,'protected_r4_files_checked':len(baseline['files']),
            'unique_files_hashed':len(checked),'frozen_primary':summary['primary'],
            'orthogonal_status':orth['status'],'large_original_RDS_rehashed':large_source,
            'extension_manifest_checked':manifest_checked,'failures':failures}

def environment():
    recorded=read_json(BASE/'qa/environment.json');actual={};mismatches=[]
    for package,version in recorded['packages'].items():
        try:actual[package]=importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:actual[package]='not installed'
        if actual[package]!=version:mismatches.append(f'{package}: expected {version}, found {actual[package]}')
    if sys.version_info[:2]!=(3,13):mismatches.append(f'Python3.13 expected, found {sys.version_info.major}.{sys.version_info.minor}')
    return {'current_python':sys.executable,'recorded_python':recorded['executable'],
            'packages':actual,'matches_recorded_statistics_environment':not mismatches,'mismatches':mismatches}

def read_table(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as stream:return list(csv.DictReader(stream,delimiter='\t'))
def compare_tables(before,after,name):
    if len(before)!=len(after):raise RuntimeError(f'{name}: model count changed during replay.')
    for old,new in zip(before,after):
        if old['analysis']!=new['analysis']:raise RuntimeError(f'{name}: model order/identity changed.')
        for key in ['n','beta','se','ci_low','ci_high','p','rank','residual_df']:
            if not same_numeric(old[key],new[key]):raise RuntimeError(f'{name}: {old["analysis"]} {key} changed.')

def replay_statistics():
    env=environment()
    if not env['matches_recorded_statistics_environment']:
        raise RuntimeError('Statistics replay requires the recorded environment. '+ '; '.join(env['mismatches']))
    frozen={name:sha(BASE/name) for name in FROZEN_OUTPUTS}
    old_models=read_table(BASE/'results/programme_models.tsv')
    old_posthoc=read_table(BASE/'results/posthoc_QA_sensitivities.tsv')
    completed=[]
    for name in SCRIPTS:
        print(f'Replaying fixed cached stage: {name}',flush=True)
        subprocess.run([sys.executable,str(BASE/name)],cwd=BASE,check=True)
        completed.append(name)
    changed=[name for name,digest in frozen.items() if sha(BASE/name)!=digest]
    if changed:raise RuntimeError('Frozen scientific outputs changed during deterministic replay: '+', '.join(changed))
    compare_tables(old_models,read_table(BASE/'results/programme_models.tsv'),'primary/fixed models')
    compare_tables(old_posthoc,read_table(BASE/'results/posthoc_QA_sensitivities.tsv'),'post-hoc models')
    verification=verify(include_artifact_manifest=False)
    if not verification['verification_passed']:raise RuntimeError(json.dumps(verification['failures']))
    return {'completed_stages':completed,'frozen_scientific_outputs_unchanged':True,
            'reviewed_model_values_reproduced':True,
            'timestamped_metadata_rewritten':True,
            'artifact_manifest_requires_refresh':MANIFEST.exists()}

def write_manifest():
    status=read_json(BASE/'Extension_status.json')
    review=status.get('final_visual_review',{})
    if not review.get('passed') or status.get('completion_status')!='complete':
        raise RuntimeError('Manifest deferred: root must finish and record the final visual/output review first.')
    review_path=local(review['record'])
    if not review_path.is_file() or sha(review_path)!=review['sha256']:
        raise RuntimeError('The final visual-review record is missing or its hash differs.')
    files=[]
    for path in sorted(BASE.rglob('*')):
        if not path.is_file() or path==MANIFEST or '__pycache__' in path.parts:continue
        files.append({'path':path.relative_to(BASE).as_posix(),'bytes':path.stat().st_size,'sha256':sha(path)})
    payload={'created_utc':datetime.now(timezone.utc).isoformat(),
             'scope':'All settled extension files except this self-referential manifest and disposable __pycache__ runtime files.',
             'files':files}
    MANIFEST.write_text(json.dumps(payload,indent=2)+'\n',encoding='utf-8')
    return {'path':str(MANIFEST),'files':len(files),'sha256':sha(MANIFEST)}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--recompute-statistics',action='store_true',help='Explicitly replay the four fixed cached Python statistics stages; no R, download or new gene search.')
    parser.add_argument('--verify-large-source',action='store_true',help='Also SHA256 the original3.22GB HPAP RDS; default verifies frozen extraction caches.')
    parser.add_argument('--write-manifest',action='store_true',help='Root finalization only, after completed visual/output review is recorded in Extension_status.json.')
    args=parser.parse_args()
    result=verify(include_artifact_manifest=not args.write_manifest,large_source=args.verify_large_source)
    result['environment']=environment()
    if not result['verification_passed']:
        print(json.dumps(result,indent=2))
        return 1
    if args.recompute_statistics:result['statistics_replay']=replay_statistics()
    if args.write_manifest:result['written_manifest']=write_manifest()
    result['default_execution_changed_scientific_files']=False
    print(json.dumps(result,indent=2))
    return 0

if __name__=='__main__':
    try:raise SystemExit(main())
    except (RuntimeError,subprocess.CalledProcessError,FileNotFoundError,KeyError,ValueError) as exc:
        print('Extension verification/replay failed: '+str(exc),file=sys.stderr)
        raise SystemExit(1)
