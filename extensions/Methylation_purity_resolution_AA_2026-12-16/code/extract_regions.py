"""Checked native-CpG regional extraction for a hash-pinned, outcome-independent BED."""
import sys
sys.dont_write_bytecode=True
from phase_guard import BASE,sha
sys.path.insert(0,str(BASE/'vendor/packages'))
import argparse,csv,gzip,hashlib,json,math,re,threading
from concurrent.futures import ThreadPoolExecutor
from statistics import median
import pybigtools
from phase_range import PhaseRangeFile,Budget,save_json,PAGE_SIZE
from bigwig_independent_decoder import IndependentBigWig

def read_tsv(path):
 with path.open(encoding='utf-8',newline='') as h:return list(csv.DictReader(h,delimiter='\t'))
def write_tsv(path,rows):
 if not rows:raise ValueError('Cannot write an undefined empty table')
 with path.open('w',encoding='utf-8',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def write_records(path,rows):
 import io
 h=io.StringIO();w=csv.DictWriter(h,fieldnames=['region_id','chrom','start0','end0','value'],delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
 with path.open('wb') as raw:
  with gzip.GzipFile(filename='',fileobj=raw,mode='wb',mtime=0) as z:z.write(h.getvalue().encode())
def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('--bed',required=True);ap.add_argument('--bed-sha256',required=True);ap.add_argument('--label',required=True)
 ap.add_argument('--preps',help='Optional newline-delimited preparation IDs')
 ap.add_argument('--offline',action='store_true');ap.add_argument('--workers',type=int,choices=[1,2,4],default=2)
 ap.add_argument('--batch-prefetch',action='store_true',help='Use separately validated multipart prefetch; numerical decoding is unchanged')
 ap.add_argument('--output',help='Relative output path inside this phase')
 args=ap.parse_args();assert re.fullmatch('[a-zA-Z0-9_]+',args.label)
 bed=(BASE/args.bed).resolve();assert bed.is_relative_to(BASE.resolve()) and sha(bed)==args.bed_sha256
 regions=[]
 with bed.open(encoding='utf-8') as h:
  for line in h:
   if not line.strip() or line.startswith('#'):continue
   f=line.rstrip().split('\t');assert len(f)>=4
   regions.append({'chrom':f[0],'start':int(f[1]),'end':int(f[2]),'region_id':f[3]})
 assert regions and len({r['region_id'] for r in regions})==len(regions)
 assert all(r['end']>r['start']>=0 for r in regions)
 tracks=read_tsv(BASE/'data/track_manifest.tsv')
 if args.preps:
  selected=set((BASE/args.preps).read_text().split());tracks=[t for t in tracks if t['prep_id'] in selected]
  assert set(t['prep_id'] for t in tracks)==selected
 tracks=sorted(tracks,key=lambda t:(t['donor'],t['cell_type'],t['signal']))
 assert tracks and len({t['url'] for t in tracks})==len(tracks)
 out=(BASE/(args.output or 'results/'+args.label)).resolve();assert out.is_relative_to(BASE.resolve())
 out.mkdir(parents=True,exist_ok=True);(out/'records').mkdir(exist_ok=True)
 write_tsv(out/'track_manifest_used.tsv',tracks)
 save_json(out/'provenance.json',{'label':args.label,'bed_sha256':sha(bed),'track_manifest_sha256':sha(out/'track_manifest_used.tsv'),
  'pybigtools':pybigtools.__version__,'interval_rule':'Native 2bp CpG dyads wholly contained in each fixed region; padded queries avoid API clipping.',
  'code_sha256':sha(__file__),'range_reader_sha256':sha(BASE/'code/bigwig_range_reader.py'),'phase_range_sha256':sha(BASE/'code/phase_range.py'),
  'batch_prefetch':args.batch_prefetch,
  'independent_decoder_sha256':sha(BASE/'code/bigwig_independent_decoder.py'),
  'batch_module_sha256':sha(BASE/'code/batch_ranges.py') if args.batch_prefetch else None,
  'fraction':'combined5mC+5hmC; rounded stored values','coverage':'processed as-stored signal; not proven uncapped original counts',
  'outcome_values_selected':False})
 save_json(out/'acquisition_summary.json',{'status':'RUNNING','label':args.label,'offline':args.offline})
 budget=Budget(max_new_bytes=2*1024**3,per_file=128*1024**2,ledger=BASE/'qa/new_network_budget.json')
 before=budget.network_bytes;lock=threading.Lock();all_records={};checks=[];completed=[]
 def extract(t):
  reader=PhaseRangeFile(t['url'],budget,args.offline)
  if args.batch_prefetch:
   from batch_ranges import prefetch_pages
   index=IndependentBigWig(reader);pages=set()
   for r in regions:
    lo=max(0,r['start']-1000);hi=min(index.chromosomes[r['chrom']][1],r['end']+1000)
    for offset,length in index.blocks_for(r['chrom'],lo,hi):
     assert length>0
     pages.update(range(offset//PAGE_SIZE,(offset+length-1)//PAGE_SIZE+1))
   prefetch_pages(reader,pages);reader.seek(0)
  bw=pybigtools.open(reader)
  chroms=bw.chroms();assert chroms.get('chr1')==248956422
  data=[];local_checks=[]
  for r in regions:
   lo=max(0,r['start']-1000);hi=min(chroms[r['chrom']],r['end']+1000)
   native=[(a,b,v) for a,b,v in bw.records(r['chrom'],lo,hi) if a>=r['start'] and b<=r['end']]
   assert len({(a,b) for a,b,v in native})==len(native)
   for a,b,v in native:
    assert b-a==2 and math.isfinite(v) and v>=0
    if t['signal']=='methylation fraction':assert v<=1
    data.append({'region_id':r['region_id'],'chrom':r['chrom'],'start0':a,'end0':b,'value':v})
  bw.close();reader.close()
  check=PhaseRangeFile(t['url'],budget,args.offline);decoder=IndependentBigWig(check)
  for r in regions:
   decoded=[(a,b,v) for a,b,v in decoder.records(r['chrom'],r['start'],r['end']) if a>=r['start'] and b<=r['end']]
   expected=[(x['start0'],x['end0'],x['value']) for x in data if x['region_id']==r['region_id']]
   assert decoded==expected,(t['prep_id'],t['signal'],r['region_id'])
   local_checks.append({'prep_id':t['prep_id'],'signal':t['signal'],'region_id':r['region_id'],'records':len(decoded),'exact_match':True})
  check.close();key=hashlib.sha256(t['url'].encode()).hexdigest()[:20]
  write_records(out/'records'/(key+'.tsv.gz'),data)
  with lock:
   all_records[(t['prep_id'],t['signal'])]=data;checks.extend(local_checks);completed.append(t['url'])
   save_json(out/'acquisition_checkpoint.json',{'completed_tracks':len(completed),'planned_tracks':len(tracks),'cumulative_new_network_bytes':budget.network_bytes,'offline':args.offline})
   print(f"{len(completed)}/{len(tracks)} {t['prep_id']} {t['signal']}: {len(data)} native CpGs; new-phase cumulative {budget.network_bytes/1024**2:.2f} MiB",flush=True)
 with ThreadPoolExecutor(max_workers=args.workers) as pool:list(pool.map(extract,tracks))
 meta={t['prep_id']:t for t in tracks};summaries=[];coupling=[]
 for prep,t in sorted(meta.items()):
  assert (prep,'coverage') in all_records and (prep,'methylation fraction') in all_records
  f=all_records[(prep,'methylation fraction')];c=all_records[(prep,'coverage')]
  for r in regions:
   fk={(x['start0'],x['end0']):x['value'] for x in f if x['region_id']==r['region_id']}
   ck={(x['start0'],x['end0']):x['value'] for x in c if x['region_id']==r['region_id']}
   shared=set(fk)&set(ck)
   coupling.append({'prep_id':prep,'region_id':r['region_id'],'n_fraction_only':len(set(fk)-set(ck)),
                    'n_coverage_only':len(set(ck)-set(fk)),'exact_coordinate_sets_equal':set(fk)==set(ck)})
   for cutoff in (1,5,10,20):
    chosen=sorted(k for k in shared if ck[k]>=cutoff);denom=sum(ck[k] for k in chosen)
    summaries.append({'donor':t['donor'],'cell_type':t['cell_type'],'assay':t['assay'],'prep_id':prep,'region_id':r['region_id'],
     'stored_coverage_cutoff':cutoff,'n_fraction':len(fk),'n_coverage':len(ck),'n_shared':len(shared),'n_qualifying_CpGs':len(chosen),
     'mean_fraction_unweighted':sum(fk[k] for k in chosen)/len(chosen) if chosen else 'NA',
     'mean_fraction_stored_coverage_weighted':sum(fk[k]*ck[k] for k in chosen)/denom if denom else 'NA',
     'median_stored_coverage':median(ck[k] for k in chosen) if chosen else 'NA'})
 write_tsv(out/'coupling_qc.tsv',coupling)
 if any(not r['exact_coordinate_sets_equal'] for r in coupling):
  save_json(out/'acquisition_summary.json',{'status':'FAIL','reason':'Unpaired fraction/coverage coordinates; inspect coupling_qc.tsv','label':args.label})
  raise RuntimeError('Fraction/coverage coordinate mismatch: biological use blocked')
 write_tsv(out/'region_values.tsv',summaries)
 write_tsv(out/'independent_decoder_comparisons.tsv',sorted(checks,key=lambda x:(x['prep_id'],x['signal'],x['region_id'])))
 save_json(out/'acquisition_summary.json',{'status':'PASS','label':args.label,'tracks':len(tracks),'preparations':len(meta),
  'regions':len(regions),'independent_decoder_comparisons':len(checks),'new_network_bytes_this_run':budget.network_bytes-before,
  'cumulative_new_phase_network_bytes':budget.network_bytes,'offline':args.offline,'outcomes_selected':False,
  'workers':args.workers,
  'batch_prefetch':args.batch_prefetch,
  'fraction_coverage_coordinate_sets_all_equal':True,
  'weighted_mean_semantics':'Stored-coverage-weighted fraction statistic only; no methylated read counts reconstructed.'})
if __name__=='__main__':main()
