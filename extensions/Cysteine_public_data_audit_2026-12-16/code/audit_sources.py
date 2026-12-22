"""Bounded ordinary-HTTPS retrieval; all persisted sources/cache/scratch on X:."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import os,json,hashlib,argparse,time
from datetime import datetime,timezone
BASE=Path(__file__).resolve().parents[1]
ROOT=BASE.parent
for key in ('TMP','TEMP','TMPDIR','PIP_CACHE_DIR','MPLCONFIGDIR','XDG_CACHE_HOME'):
 p=BASE/'tmp'/key.lower();p.mkdir(parents=True,exist_ok=True);os.environ[key]=str(p)
import requests

def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(8388608),b''):h.update(b)
 return h.hexdigest()

def guard(name):
 baseline=ROOT/'SLC7A2_splicing_pilot_2026-12-15/qa/protected_r4_baseline.json'
 j=json.loads(baseline.read_text());rows=[]
 for r in j['files']:
  p=ROOT/r['path'];assert sha(p)==r['sha256'],str(p);rows.append(r['path'])
 out={'status':'PASS','unchanged_r4_files':len(rows),'baseline_sha256':sha(baseline),
      'checked_utc':datetime.now(timezone.utc).isoformat()}
 (BASE/'qa').mkdir(exist_ok=True);(BASE/'qa'/name).write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out))

def fetch(name,url,limit=20*1024**2):
 assert Path(name).name==name and url.startswith('https://')
 out=BASE/'sources';out.mkdir(exist_ok=True)
 log=BASE/'qa/retrieval.jsonl';log.parent.mkdir(exist_ok=True)
 prior=[json.loads(s) for s in log.read_text().splitlines()] if log.exists() else []
 used=sum(r.get('bytes',0) for r in prior)
 assert used<100*1024**2,'Phase download cap'
 limit=min(limit,100*1024**2-used)
 assert not (out/name).exists(),'Preserve source snapshots; use a new name'
 rdata={'name':name,'url':url,'retrieved_utc':datetime.now(timezone.utc).isoformat()}
 try:
  with requests.get(url,timeout=(15,45),stream=True) as r:
   rdata.update(status=r.status_code,final_url=r.url,headers=dict(r.headers))
   body=bytearray()
   for b in r.iter_content(65536):
    if len(body)+len(b)>limit:raise RuntimeError('Per-source size cap exceeded')
    body.extend(b)
   (out/name).write_bytes(body)
   rdata.update(bytes=len(body),sha256=sha(out/name),magic=bytes(body[:24]).decode('ascii',errors='replace'))
 except Exception as e:rdata.update(error=repr(e))
 with log.open('a',encoding='utf-8') as f:f.write(json.dumps(rdata)+'\n')
 print(json.dumps({k:v for k,v in rdata.items() if k!='headers'}),flush=True)
 return rdata

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['guard','fetch']);ap.add_argument('name');ap.add_argument('url',nargs='?');args=ap.parse_args()
 if args.mode=='guard':guard(args.name)
 else:fetch(args.name,args.url)
