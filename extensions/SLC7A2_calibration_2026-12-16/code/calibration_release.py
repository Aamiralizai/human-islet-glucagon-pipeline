"""Read the independently certified bound; do not infer failures from missing data."""
from pathlib import Path
import hashlib,json,sys
sys.dont_write_bytecode=True
CAL=Path(__file__).resolve().parents[1]
PROJECT=CAL.parent

def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def final_futility():
    file=CAL/'qa/FINAL_FUTILITY_AUDIT.json'
    if not file.exists():return None
    pointer=json.loads(file.read_text())
    def resolve(value):
        path=(PROJECT/value).resolve()
        if not path.is_relative_to(CAL.resolve()):raise ValueError('Proof path escapes calibration folder')
        return path
    for item in pointer['artifacts']:
        if digest(resolve(item['path']))!=item['sha256']:raise ValueError('Futility evidence changed: '+item['path'])
    if digest(resolve(pointer['source_script']))!=pointer['source_script_sha256']:
        raise ValueError('Independent proof script changed')
    path=resolve(pointer['certificate_json'])
    cert=json.loads(path.read_text())
    gates=json.loads((CAL/'design_review/PROPOSED_GATES_v1.json').read_text())
    if cert['candidate_count']!=40 or cert['min_required']!=gates['cohort_model_gate']['min_independent_donors']:
        raise ValueError('Proof differs from frozen cohort plan')
    if cert['confirmed_passes']+cert['confirmed_failures']!=cert['evaluated_complete_donors']:
        raise ValueError('Invalid complete-profile partition')
    if cert['unknown_count']!=40-cert['evaluated_complete_donors']:
        raise ValueError('Unknown donors incorrectly counted')
    if cert['max_possible_joint_passes']!=40-cert['confirmed_failures']:
        raise ValueError('Invalid optimistic bound')
    if cert['futile']!=(cert['max_possible_joint_passes']<cert['min_required']):
        raise ValueError('Invalid stopping decision')
    return {'certificate':cert,'certificate_path':path,'pointer':pointer,
        'report_path':resolve(pointer['report']),'certificate_sha256':digest(path)}
