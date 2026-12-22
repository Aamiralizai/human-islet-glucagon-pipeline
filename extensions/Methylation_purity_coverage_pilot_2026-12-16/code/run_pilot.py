"""Verify or replay the completed measurement pilot without network access."""
import sys
sys.dont_write_bytecode=True
from pilot_guard import BASE,ROOT,sha256,verify_manifest,verify_protected
from pathlib import Path
import argparse,json,os,subprocess
MANIFEST=BASE/'OUTPUT_MANIFEST.json'
def run(relative,*args):
 r=subprocess.run([sys.executable,str(BASE/relative),*args],cwd=BASE,env=os.environ.copy(),capture_output=True,text=True)
 if r.returncode:
  print(r.stdout);print(r.stderr,file=sys.stderr);raise RuntimeError('Stage failed: '+relative)
 print('PASS '+relative,flush=True)
def verify_inputs():
 verify_manifest(BASE/'source_purity',BASE/'source_purity/SOURCE_MANIFEST.json')
 expected='88501d8fa3d14759f2296295cb8cfd42ab6c86ea3ff833c27a9c4026f3f7ea40'
 assert sha256(ROOT/'Submission_revision_r4_2026-11-24/release/retained_analyses/tables/primary_donor_whitelist.tsv')==expected
 f=json.loads((BASE/'regions/PANEL_FREEZE.json').read_text())
 for r in f['files']:assert sha256(BASE/'regions'/r['path'])==r['sha256']
def retained(p):
 n=p.relative_to(BASE).as_posix()
 if n=='OUTPUT_MANIFEST.json' or n.endswith('.partial') or '__pycache__' in p.parts:return False
 if n.startswith('qa/root/replay/') or n=='qa/root/latest_replay.json' or n.startswith('design_review/root_replay/'):return False
 if n.startswith('data/tmp/'):return n.startswith('data/tmp/bigwig_engine/packages/') or n.startswith('data/tmp/bigwig_engine/wheels/')
 return True
def seal():
 s=json.loads((BASE/'results/FINAL_PILOT_STATUS.json').read_text());assert s['adult_pairs']==38 and s['tracks']==152
 verify_inputs();protected=verify_protected()
 (BASE/'qa/root/final_protection_check.json').write_text(json.dumps(protected,indent=2)+'\n',encoding='utf-8')
 files=[{'path':p.relative_to(BASE).as_posix(),'bytes':p.stat().st_size,'sha256':sha256(p)} for p in sorted(BASE.rglob('*')) if p.is_file() and retained(p)]
 MANIFEST.write_text(json.dumps({'phase':'methylation_purity_coverage_2026-12-16','files':files,'scope':'Retained code, evidence, results, figures and caches; scratch and named replay paths excluded.'},indent=2)+'\n',encoding='utf-8')
 print(json.dumps({'sealed_files':len(files),'manifest_sha256':sha256(MANIFEST)}))
def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('mode',choices=['verify','replay','seal']);args=ap.parse_args()
 if args.mode=='seal':seal();return
 result=verify_protected();verify_inputs();result['current_release']=verify_manifest(BASE,MANIFEST)
 if args.mode=='verify':print(json.dumps(result,indent=2));return
 for script in ['source_purity/code/build_candidate_manifest.py','regions/build_region_panel.py',
                'regions/verify_region_panel.py','design_review/audit_metadata_and_design.py',
                'code/summarize_purity.py','code/design_precision.py']:run(script)
 run('code/bigwig_pilot.py','--all','--offline','--workers','2','--validate-independent','--output','qa/root/replay/coverage')
 original=BASE/'results/coverage';replayed=BASE/'qa/root/replay/coverage'
 stable=list((original/'records').glob('*'))
 stable += [original/n for n in ['region_metrics.tsv','preparation_metrics.tsv','preparation_region_metrics.tsv',
             'paired_donor_metrics.tsv','track_manifest_used.tsv','independent_decoder_comparisons.tsv','provenance.json']]
 for p in stable:assert sha256(p)==sha256(replayed/p.relative_to(original)),str(p)
 run('design_review/audit_coordinate_records.py','--input','qa/root/replay/coverage','--offline','--output-dir','design_review/root_replay')
 assert sha256(BASE/'design_review/paired_reference_cpg_metrics.tsv')==sha256(BASE/'design_review/root_replay/paired_reference_cpg_metrics.tsv')
 run('design_review/common_cpg_retention.py','--input','qa/root/replay/coverage','--output-dir','design_review/root_replay/common_cpg')
 for p in (BASE/'design_review/common_cpg').glob('*'):
  if p.is_file():assert sha256(p)==sha256(BASE/'design_review/root_replay/common_cpg'/p.name),p.name
 run('code/make_pilot_figure.py');run('code/finalize_report.py')
 verify_manifest(BASE,MANIFEST);verify_protected()
 proof={'status':'PASS','network_access_by_bigwig_replay':False,'byte_identical_engine_artifacts':len(stable),
        'independent_paired_reference_table_byte_identical':True,'all_retained_release_files_unchanged':True,
        'r4_and_prior_sealed_releases_unchanged':True}
 (BASE/'qa/root/latest_replay.json').write_text(json.dumps(proof,indent=2)+'\n',encoding='utf-8')
 print(json.dumps(proof,indent=2))
if __name__=='__main__':main()
