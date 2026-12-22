"""Release verification and retained-evidence replay; no phenotype models."""
from pathlib import Path
import argparse, csv, datetime, hashlib, importlib.util, json, os, subprocess, sys
sys.dont_write_bytecode = True
from calibration_release import final_futility
CAL = Path(__file__).resolve().parents[1]
TMP = CAL / 'data/tmp/pipeline'
TMP.mkdir(parents=True, exist_ok=True)
os.environ.update(TMP=str(TMP), TEMP=str(TMP), PYTHONDONTWRITEBYTECODE='1', MPLCONFIGDIR=str(TMP/'matplotlib'))
FROZEN = {
    'independent_qc/futility/FUTILITY_AUDIT_RULE_v1.json': '31fcb031c37930e6935f8b2a9a715243b53f17d46cfbc3891476ac1990a61a8c',
    'design_review/PROPOSED_GATES_v1.json': '40aa01f1c05ca0b35bb7f3259d90827442f7faad816c421d79ad1e06a22d9656',
    'controls/selected_control_manifest.tsv': '169c8af9e9178be342d8bf04b6682f0d237994b3323c41a60a3657d11411365f',
    'controls/selection_rule_precount.json': '1ad0480ddc3d40b0c8a4677b28a5da44df519e1eb2390db5cb1fd359caf2bc68',
    'independent_qc/START_CLUSTER_CLARIFICATION_v1.json': '615b13164cc1d14dc796d5fec442598a950b668c1119959f71d5012d57e310e5',
    'plans/COHORT_MEASUREMENT_SOURCES40.tsv': '85ef00e53df598a3eaa868d9a24b4e4e2876557de388cac071c615bba639196c',
}

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(4*1024*1024),b''): h.update(block)
    return h.hexdigest()

def load_module(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    return m

def guards():
    protected=load_module('calibration_release_guards',CAL/'code/initialize_calibration.py').verify_guard()
    for name,expected in FROZEN.items():
        if sha(CAL/name)!=expected: raise ValueError('Frozen input changed: '+name)
    plan=json.loads((CAL/'plans/CALIBRATION_STAGE_PLAN.freeze.json').read_text())
    if sha(CAL/'plans/CALIBRATION_STAGE_PLAN.md')!=plan['sha256']: raise ValueError('Stage plan changed')
    snapshot=json.loads((CAL/'qa/FOUR_LIBRARY_SNAPSHOT.json').read_text())
    for row in snapshot['files']:
        p=CAL/row['path']
        if not p.exists() or p.stat().st_size!=row['bytes'] or sha(p)!=row['sha256']:
            raise ValueError('Four-library snapshot changed: '+row['path'])
    protected.update(frozen_inputs_checked=len(FROZEN)+1, four_library_snapshot_files=len(snapshot['files']))
    proof=final_futility()
    if proof:protected.update(independent_futility_certified=proof['certificate']['futile'],maximum_possible_technical_passes=proof['certificate']['max_possible_joint_passes'])
    return protected

def verify():
    report=guards()
    manifest=json.loads((CAL/'OUTPUT_MANIFEST.json').read_text())
    for row in manifest['files']:
        p=CAL/row['path']
        if not p.exists() or p.stat().st_size!=row['bytes'] or sha(p)!=row['sha256']:
            raise ValueError('Release artifact changed: '+row['path'])
    report.update(mode='verify',release_files_verified=len(manifest['files']),network_used=False,models_fitted=False)
    return report

def seal():
    report=guards()
    for name in ['CALIBRATION_REPORT.md','README.md','figures/Figure1_four_library_calibration.svg',
                 'figures/Figure2_cohort_measurement_audit.svg','figures/Figure3_all_donor_gate_components.svg',
                 'results/cohort_measurement/FINAL_MEASUREMENT_RELEASE.json','results/final_calibration_status.json',
                 'qa/FINAL_PIPELINE_VALIDATION.json','legacy_r4_input_audit/T07_corrected_verified_gene_inputs.tsv']:
        if not (CAL/name).is_file(): raise ValueError('Missing final artifact: '+name)
    (CAL/'qa/final_protection_check.json').write_text(json.dumps(report,indent=2)+'\n')
    files=[]
    for p in sorted(CAL.rglob('*')):
        if not p.is_file(): continue
        rel=p.relative_to(CAL).as_posix()
        if rel=='OUTPUT_MANIFEST.json' or rel.startswith('data/tmp/') or '/tmp/' in rel or '__pycache__' in p.parts:
            continue
        files.append({'path':rel,'bytes':p.stat().st_size,'sha256':sha(p)})
    manifest={'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'scope':'Calibration release; persistent temporary caches excluded. Full BAM MD5 not verified by range evidence.',
        'guard':report,'files':files}
    (CAL/'OUTPUT_MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
    return {'mode':'seal','files':len(files),'network_used':False,'models_fitted':False}

def replay_futility_from_cohort(folder):
    proof=final_futility()
    if not proof:return None
    cert=proof['certificate']
    with (folder/'cohort_donor_gate_summary.tsv').open(newline='') as f:rows=list(csv.DictReader(f,delimiter='\t'))
    complete=[r for r in rows if r['target_source_status']=='validated' and r['controls_source_status']=='all_validated']
    if sorted(r['donor'] for r in complete)!=sorted(cert['complete_donorIDs']):raise ValueError('Complete-profile set differs from certified proof')
    yes=lambda x:str(x).lower()=='true'
    passes=sum(yes(r['both_target_flanks_pass']) and yes(r['control_panel_pass']) for r in complete)
    failures=len(complete)-passes
    target_failures=sum(not yes(r['both_target_flanks_pass']) for r in complete)
    maximum=40-failures
    if (passes,failures,maximum)!=(cert['confirmed_passes'],cert['confirmed_failures'],cert['max_possible_joint_passes']):raise ValueError('Raw recount does not reproduce futility bound')
    if target_failures!=cert['confirmed_target_both_flank_failures']:raise ValueError('Target-only bound differs')
    result={'complete_profiles':len(complete),'passes':passes,'failures':failures,'unknown':40-len(complete),
        'maximum_possible':maximum,'minimum_required':cert['min_required'],'futile':maximum<cert['min_required'],
        'target_failures':target_failures,'missing_or_partial_counted_as_failures':False}
    (folder/'futility_bound_replayed_from_raw_cohort.json').write_text(json.dumps(result,indent=2)+'\n')
    return result

def replay():
    before=guards()
    script=CAL/'independent_qc/independent_gate_audit.py'
    config=CAL/'qa/COHORT_REPLAY_CONFIG.json'
    if not config.exists(): raise ValueError('Final cohort replay configuration is not available yet')
    cfg=json.loads(config.read_text())
    for key,expected in cfg['input_sha256'].items():
        if sha(CAL/cfg[key])!=expected:raise ValueError('Cohort replay manifest changed: '+key)
    reports=[]
    for label,extra in [('pilot',[]),('cohort',[
        '--profile-manifest',str(CAL/cfg['profile_manifest']),
        '--control-profile-manifest',str(CAL/cfg['control_profile_manifest']),
        '--engine-measurements',str(CAL/cfg['engine_measurements'])])]:
        out=TMP/'replay'/label;out.mkdir(parents=True,exist_ok=True)
        cmd=[sys.executable,str(script),'--label',label,'--output-dir',str(out),*extra]
        subprocess.run(cmd,check=True,env=os.environ.copy())
        audit=json.loads((out/f'{label}_gate_audit.json').read_text())
        comparison=audit['engine_measurement_comparisons']
        if comparison.get('mismatches',0): raise ValueError('Independent engine comparison failed')
        matched=[]
        for suffix in ['flank_gate_components.tsv','donor_gate_summary.tsv','control_adequacy.tsv',
                       'independent_junction_measurements.tsv','leave_one_start_deletions.tsv','frozen_rule_agreement.tsv']:
            name=f'{label}_{suffix}'
            reference=CAL/'independent_qc'/name
            if reference.exists():
                if sha(reference)!=sha(out/name): raise ValueError('Replay differs from release: '+name)
                matched.append(name)
        reports.append({'label':label,'engine_comparisons':comparison,'exact_output_tables':matched})
        agreement=out/f'{label}_frozen_rule_agreement.json'
        if agreement.exists() and json.loads(agreement.read_text()).get('mismatches',0):raise ValueError('Frozen gate agreement failed')
    futility_replay=replay_futility_from_cohort(TMP/'replay/cohort')
    figure_dir=TMP/'replay/figures';figure_dir.mkdir(parents=True,exist_ok=True)
    for name in ['plot_calibration.py','plot_cohort.py']:
        subprocess.run([sys.executable,str(CAL/'code'/name),'--output-dir',str(figure_dir)],check=True,env=os.environ.copy())
    figures=[]
    for p in sorted(figure_dir.glob('Figure*')):
        reference=CAL/'figures'/p.name
        if not reference.is_file() or sha(reference)!=sha(p): raise ValueError('Figure replay differs: '+p.name)
        figures.append(p.name)
    after=guards()
    return {'mode':'replay','guard_before':before,'guard_after':after,'replays':reports,
            'futility_bound_replayed':futility_replay,'identical_figure_artifacts':figures,'network_used':False,'models_fitted':False,'all_replay_outputs_under':str(TMP/'replay')}

def legacy_replay():
    before=guards()
    gene_dir=TMP/'legacy_replay/gene_inputs';gene_dir.mkdir(parents=True,exist_ok=True)
    model_dir=TMP/'legacy_replay/models';model_dir.mkdir(parents=True,exist_ok=True)
    subprocess.run([sys.executable,str(CAL/'design_review/audit_r4_expression_inputs.py'),
                    '--output-dir',str(gene_dir)],check=True,env=os.environ.copy())
    compared=[]
    for generated in sorted(gene_dir.iterdir()):
        if not generated.is_file():continue
        reference=CAL/'design_review'/generated.name
        if not reference.is_file() or sha(reference)!=sha(generated):
            raise ValueError('Legacy gene-input reconstruction differs: '+generated.name)
        compared.append(generated.name)
    matrix=gene_dir/'r4_ALL36_CORRECTED_gene_expression56.tsv'
    subprocess.run([sys.executable,str(CAL/'design_review/run_legacy_T07_safety_audit.py'),
                    '--output-dir',str(model_dir),'--gene-input',str(matrix)],check=True,env=os.environ.copy())
    for generated in sorted(model_dir.iterdir()):
        if not generated.is_file():continue
        reference=CAL/'legacy_r4_input_audit'/generated.name
        if not reference.is_file() or sha(reference)!=sha(generated):
            raise ValueError('Legacy model replay differs: '+generated.name)
        compared.append(generated.name)
    return {'mode':'legacy-replay','exact_artifacts':compared,'guard_before':before,'guard_after':guards(),
        'network_used':False,'AA_values_read_only_for_previously_reported_legacy_models':True,
        'new_SLC7A2_models_fitted':False,'outputs_under':str(TMP/'legacy_replay')}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',choices=['preflight','verify','replay','legacy-replay','seal'],default='verify')
    args=p.parse_args()
    result=guards() if args.mode=='preflight' else verify() if args.mode=='verify' else replay() if args.mode=='replay' else legacy_replay() if args.mode=='legacy-replay' else seal()
    (TMP/(args.mode+'_result.json')).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__': main()
