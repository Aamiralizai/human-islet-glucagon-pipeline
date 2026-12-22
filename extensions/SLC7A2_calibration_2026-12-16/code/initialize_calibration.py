"""Initialize a separate calibration phase and guard prior scientific releases."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,os,sys
CAL=Path(__file__).resolve().parents[1]
PROJECT=CAL.parent
PILOT=PROJECT/'SLC7A2_splicing_pilot_2026-12-15'
sys.dont_write_bytecode=True
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for block in iter(lambda:f.read(8388608),b''):h.update(block)
 return h.hexdigest()
def verify_guard():
 old=json.loads((PILOT/'OUTPUT_MANIFEST.json').read_text())
 for r in old['files']:
  p=PILOT/r['path'];assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],r['path']
 r4=json.loads((PILOT/'qa/protected_r4_baseline.json').read_text())
 for r in r4['files']:assert sha(PROJECT/r['path'])==r['sha256'],r['path']
 return {'pilot_manifest_sha256':sha(PILOT/'OUTPUT_MANIFEST.json'),'pilot_files_unchanged':len(old['files']),
         'r4_files_unchanged':len(r4['files']),'checked_utc':datetime.now(timezone.utc).isoformat()}
def main():
 for name in ['code','plans','qa','data/tmp','results','figures']: (CAL/name).mkdir(parents=True,exist_ok=True)
 os.environ['TMP']=os.environ['TEMP']=str(CAL/'data/tmp')
 result=verify_guard()
 guard=CAL/'qa/initial_protection_check.json'
 if not guard.exists():guard.write_text(json.dumps(result,indent=2)+'\n')
 for source,target in [(PILOT/'OUTPUT_MANIFEST.json',CAL/'qa/protected_pilot_manifest.json'),(PILOT/'qa/protected_r4_baseline.json',CAL/'qa/protected_r4_baseline.json')]:
  if target.exists():assert sha(source)==sha(target)
  else:target.write_bytes(source.read_bytes())
 print(json.dumps(result,indent=2),flush=True)
if __name__=='__main__':main()
