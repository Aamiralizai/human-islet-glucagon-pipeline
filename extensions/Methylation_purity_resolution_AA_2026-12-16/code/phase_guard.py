"""New phase environment and read-only guards; never initialize old phase caches."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import os,json,hashlib
from datetime import datetime,timezone
BASE=Path(__file__).resolve().parents[1]
ROOT=BASE.parent
for key in ('TMP','TEMP','TMPDIR','PIP_CACHE_DIR','MPLCONFIGDIR','XDG_CACHE_HOME'):
 p=BASE/'data/tmp'/key.lower();p.mkdir(parents=True,exist_ok=True);os.environ[key]=str(p)
os.environ['PYTHONDONTWRITEBYTECODE']='1'
def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  for b in iter(lambda:f.read(8388608),b''):h.update(b)
 return h.hexdigest()
def verify(base,manifest):
 j=json.loads(manifest.read_text(encoding='utf-8'))
 for r in j['files']:
  p=base/r['path']
  assert 'bytes' not in r or p.stat().st_size==r['bytes'],str(p)
  assert sha(p)==r['sha256'],str(p)
 return {'unchanged_files':len(j['files']),'manifest_sha256':sha(manifest)}
def guard():
 old=ROOT/'SLC7A2_splicing_pilot_2026-12-15'
 names=['SLC7A2_splicing_pilot_2026-12-15','SLC7A2_calibration_2026-12-16','Methylation_purity_coverage_pilot_2026-12-16']
 r={'checked_utc':datetime.now(timezone.utc).isoformat(),'r4':verify(ROOT,old/'qa/protected_r4_baseline.json')}
 for n in names:r[n]=verify(ROOT/n,ROOT/n/'OUTPUT_MANIFEST.json')
 return r
if __name__=='__main__':
 r=guard();out=BASE/'qa';out.mkdir(exist_ok=True)
 name=sys.argv[1] if len(sys.argv)>1 else 'protection_check.json';assert Path(name).name==name
 (out/name).write_text(json.dumps(r,indent=2)+'\n',encoding='utf-8');print(json.dumps(r,indent=2))
