"""Regional technical extraction only; no function values or biological model.

Online: --donors <authorized-donor-codes> --validate-independent
All candidates: --all
Offline replay: --all --offline --output qa/engine/offline_replay
All source/region identities are pinned before region values are decoded.
"""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import os
METH=Path(__file__).resolve().parents[1]
TMP=METH/'data/tmp/bigwig_engine'
for key in ['TMP','TEMP','TMPDIR','MPLCONFIGDIR','PIP_CACHE_DIR']:
    os.environ[key]=str(TMP/key.lower());Path(os.environ[key]).mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(TMP/'packages'))
import argparse,csv,gzip,hashlib,io,json,math,struct
import threading
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import pybigtools
from bigwig_range_reader import CheckedRangeFile,Budget,save_json
from bigwig_independent_decoder import IndependentBigWig

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def write_tsv(frame,path):
    path.parent.mkdir(parents=True,exist_ok=True)
    frame.to_csv(path,sep='\t',index=False,lineterminator='\n',float_format='%.12g',na_rep='NA')

def write_records(frame,path):
    data=frame.to_csv(sep='\t',index=False,lineterminator='\n',float_format='%.12g',na_rep='NA').encode()
    with path.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0) as compressed:compressed.write(data)

def pct(mask):return float(np.mean(mask)*100) if len(mask) else np.nan

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--donors',nargs='+');ap.add_argument('--all',action='store_true')
    ap.add_argument('--offline',action='store_true');ap.add_argument('--validate-independent',action='store_true')
    ap.add_argument('--workers',type=int,choices=[1,2],default=1)
    ap.add_argument('--output',default='results/coverage');args=ap.parse_args()
    if not args.all and not args.donors:ap.error('Select --donors or --all explicitly')
    out=(METH/args.output).resolve()
    if not out.is_relative_to(METH.resolve()):raise ValueError('Output must stay within the new X: pilot folder')
    out.mkdir(parents=True,exist_ok=True);(out/'records').mkdir(exist_ok=True)
    source=METH/'source_purity/tables/adult_paired_candidate_tracks.tsv'
    bed=METH/'regions/technical_regions_v1.bed'
    ref=METH/'regions/reference_cpg_positions_v1.tsv'
    freeze=json.loads((METH/'regions/PANEL_FREEZE.json').read_text())
    for item in freeze['files']:
        path=METH/'regions'/item['path']
        if path.stat().st_size!=item['bytes'] or sha(path)!=item['sha256']:
            raise RuntimeError('Frozen panel file changed: '+item['path'])

    wanted=['donor','cell_type','assay','prep_id','signal','modification','url']
    tracks=pd.read_csv(source,sep='\t',usecols=wanted)[wanted]
    if args.donors:tracks=tracks[tracks.donor.isin(args.donors)]
    tracks=tracks.sort_values(['donor','cell_type','signal']).reset_index(drop=True)
    if tracks.empty:raise ValueError('No requested tracks')
    if tracks.url.duplicated().any():raise ValueError('Duplicated track URL')
    write_tsv(tracks,out/'track_manifest_used.tsv')
    manifest_hash=sha(out/'track_manifest_used.tsv')
    regions=pd.read_csv(bed,sep='\t',comment='#',header=None,names=['chrom','start0','end0','region_id'])
    sites=pd.read_csv(ref,sep='\t')
    cpg={r:{'C':set(g.c_start0),'G':set(g.g_start0)} for r,g in sites.groupby('region_id')}
    provenance={'track_manifest_sha256':manifest_hash,'source_candidate_table_sha256':sha(source),'bed_sha256':sha(bed),'reference_cpg_sha256':sha(ref),
        'panel_freeze_sha256':sha(METH/'regions/PANEL_FREEZE.json'),'pybigtools_version':pybigtools.__version__,
        'signal_interpretation':'fraction:combined5mC+5hmC;coverage:as-stored processed coverage signal, exact export command unresolved',
        'missing_handling':'Absent interval is absent, never set to zero; fraction zero is preserved',
        'no_outcomes_or_associations':True}
    save_json(out/'provenance.json',provenance)
    budget=Budget();before=budget.network_bytes
    all_metrics=[];all_records={};network=[];independent=[]
    aggregate_lock=threading.Lock();completed_urls=[]
    def extract_one(index_track):
        idx,track=index_track
        local_independent=[]
        key=hashlib.sha256(track.url.encode()).hexdigest()[:20]
        reader=CheckedRangeFile(track.url,budget=budget,offline=args.offline)
        h=struct.unpack('<IHH',reader.read(8))
        if h[0]!=0x888FFC26 or h[1]!=4:raise ValueError('Unsupported bigWig format')
        reader.seek(0);bw=pybigtools.open(reader)
        if bw.chroms().get('chr1')!=248956422:raise ValueError('Chromosome lengths do not match GRCh38')
        rawrows=[];trackmetrics=[]
        for region in regions.itertuples(index=False):


            lo=max(0,int(region.start0)-1000);hi=min(bw.chroms()[region.chrom],int(region.end0)+1000)
            padded=list(bw.records(region.chrom,lo,hi))
            records=[(a,b,v) for a,b,v in padded if b>region.start0 and a<region.end0]
            if any(a==lo or b==hi for a,b,v in records):
                raise ValueError('Potential padded-query clipping; larger static padding needs review')
            if any(not math.isfinite(v) for a,b,v in records):raise ValueError('Nonfinite stored signal')
            if len({(a,b) for a,b,v in records})!=len(records):raise ValueError('Duplicate interval in region')
            if any(a>=b for a,b,v in records):raise ValueError('Invalid stored interval')
            values=np.array([v for a,b,v in records],dtype=float)
            widths=[b-a for a,b,v in records]
            starts={a for a,b,v in records};C=cpg[region.region_id]['C'];G=cpg[region.region_id]['G']
            m=dict(track)
            m.update({'region_id':region.region_id,'chrom':region.chrom,'region_start0':region.start0,'region_end0':region.end0,
                'n_records':len(records),'n_reference_CpGs':len(C),'n_reference_CpGs_observed_Cstart':len(C&starts),
                'n_reference_CpGs_observed_Gstart':len(G&starts),'record_width_min':min(widths) if widths else np.nan,
                'record_width_max':max(widths) if widths else np.nan,'signal_min':float(values.min()) if len(values) else np.nan,
                'signal_median':float(np.median(values)) if len(values) else np.nan,'signal_max':float(values.max()) if len(values) else np.nan,
                'pct_signal_integerlike':pct(np.abs(values-np.round(values))<1e-6),'pct_signal_zero':pct(values==0),
                'pct_signal_ge10':pct(values>=10) if track.signal=='coverage' else np.nan,
                'pct_signal_eq255':pct(values==255) if track.signal=='coverage' else np.nan,
                'fraction_outside_0_1':int(((values<0)|(values>1)).sum()) if track.signal=='methylation fraction' else 0})
            trackmetrics.append(m)
            for threshold in [1,5,20]:
                m[f'pct_signal_ge{threshold}']=pct(values>=threshold) if track.signal=='coverage' else np.nan
            m['signal_q25']=float(np.quantile(values,.25)) if len(values) else np.nan
            m['signal_q75']=float(np.quantile(values,.75)) if len(values) else np.nan
            m['n_negative_signal']=int((values<0).sum())
            rawrows.extend({'region_id':region.region_id,'chrom':region.chrom,'start0':a,'end0':b,'value':v} for a,b,v in records)
        records=pd.DataFrame(rawrows,columns=['region_id','chrom','start0','end0','value'])
        write_records(records,out/'records'/f'{key}.tsv.gz')
        write_tsv(pd.DataFrame(trackmetrics),out/'records'/f'{key}.region_metrics.tsv')
        bw.close();reader.close()
        if args.validate_independent:
            check=CheckedRangeFile(track.url,budget=budget,offline=args.offline)
            independent_decoder=IndependentBigWig(check)
            for region in regions.itertuples(index=False):
                decoded=independent_decoder.records(region.chrom,int(region.start0),int(region.end0))
                trusted=records[records.region_id==region.region_id]
                expected=list(trusted[['start0','end0','value']].itertuples(index=False,name=None))
                if decoded!=expected:raise ValueError(f'Independent decoder mismatch:{track.prep_id}/{track.signal}/{region.region_id}')
                local_independent.append({'url':track.url,'region_id':region.region_id,'n_records':len(decoded),'exact_match':True})
            check.close()
        with aggregate_lock:
            all_metrics.extend(trackmetrics);all_records[(track.prep_id,track.signal)]=records
            network.append(reader.report());independent.extend(local_independent);completed_urls.append(track.url)
            print(f'{len(completed_urls)}/{len(tracks)} {track.donor} {track.cell_type} {track.signal}: {len(records)} intervals; cumulative HTTP {budget.network_bytes/1024**2:.2f} MiB',flush=True)
            save_json(out/'acquisition_checkpoint.json',{'tracks_completed':len(completed_urls),'tracks_planned':len(tracks),
                'completed_urls':sorted(completed_urls),'budget_network_bytes':budget.network_bytes,'offline':args.offline})
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        list(executor.map(extract_one,tracks.iterrows()))
    metrics=pd.DataFrame(all_metrics).sort_values(['donor','cell_type','signal','region_id'])
    write_tsv(metrics,out/'region_metrics.tsv')
    preparations=[];prep_regions=[]
    prep_meta=tracks[['donor','cell_type','assay','prep_id']].drop_duplicates()
    for prep in prep_meta.itertuples(index=False):
        frac=all_records[(prep.prep_id,'methylation fraction')]
        cov=all_records[(prep.prep_id,'coverage')]
        for region in list(regions.region_id)+['ALL_REGIONS']:
            f=frac if region=='ALL_REGIONS' else frac[frac.region_id==region]
            c=cov if region=='ALL_REGIONS' else cov[cov.region_id==region]
            fk={(r.region_id,r.start0,r.end0):r.value for r in f.itertuples(index=False)}
            ck={(r.region_id,r.start0,r.end0):r.value for r in c.itertuples(index=False)}
            common=set(fk)&set(ck);union=set(fk)|set(ck)
            selected=list(cpg) if region=='ALL_REGIONS' else [region]
            reference={(r,p) for r in selected for p in cpg[r]['C']}
            cstart={(r,a):v for (r,a,b),v in ck.items()}
            fstart={(r,a):v for (r,a,b),v in fk.items()}
            hit=reference&set(cstart)
            values=np.array(list(ck.values()))
            m=prep._asdict();m.update({'region_id':region,'n_reference_CpGs':len(reference),'n_fraction_intervals':len(fk),
                'n_coverage_intervals':len(ck),'n_fraction_coverage_exact_common':len(common),
                'n_fraction_coverage_union':len(union),'n_fraction_only_intervals':len(set(fk)-set(ck)),
                'n_coverage_only_intervals':len(set(ck)-set(fk)),
                'n_reference_CpGs_cov_Cstart':len(hit),'n_reference_CpGs_frac_Cstart':len(reference&set(fstart)),
                'pct_reference_CpGs_cov_Cstart':len(hit)/len(reference)*100 if reference else np.nan,
                'pct_reference_CpGs_cov_ge10_Cstart':sum(cstart[p]>=10 for p in hit)/len(reference)*100 if reference else np.nan,
                'n_zero_fraction_positive_cov':sum(fk[p]==0 and ck[p]>0 for p in common),
                'stored_coverage_min':float(values.min()) if len(values) else np.nan,
                'stored_coverage_median':float(np.median(values)) if len(values) else np.nan,
                'stored_coverage_max':float(values.max()) if len(values) else np.nan,
                'pct_observed_coverage_ge10':pct(values>=10),'pct_observed_coverage_eq255':pct(values==255),
                'pct_observed_coverage_integerlike':pct(np.abs(values-np.round(values))<1e-6)})
            m['stored_coverage_q25']=float(np.quantile(values,.25)) if len(values) else np.nan
            m['stored_coverage_q75']=float(np.quantile(values,.75)) if len(values) else np.nan
            m['n_negative_coverage']=int((values<0).sum())
            for threshold in [1,5,20]:
                m[f'pct_observed_coverage_ge{threshold}']=pct(values>=threshold)
                m[f'pct_reference_CpGs_cov_ge{threshold}_Cstart']=sum(cstart[p]>=threshold for p in hit)/len(reference)*100 if reference else np.nan
            if region=='ALL_REGIONS':preparations.append(m)
            else:prep_regions.append(m)
    write_tsv(pd.DataFrame(preparations),out/'preparation_metrics.tsv')
    write_tsv(pd.DataFrame(prep_regions),out/'preparation_region_metrics.tsv')

    paired=[]
    for donor,g in prep_meta.groupby('donor'):
        preps=dict(zip(g.cell_type,g.prep_id))
        if set(preps)!={'alpha','beta'}:continue
        aa=all_records[(preps['alpha'],'coverage')];bb=all_records[(preps['beta'],'coverage')]
        ac={(r.region_id,r.start0,r.end0):r.value for r in aa.itertuples(index=False)}
        bc={(r.region_id,r.start0,r.end0):r.value for r in bb.itertuples(index=False)}
        shared=set(ac)&set(bc);un=set(ac)|set(bc)
        reference={(r,p) for r,v in cpg.items() for p in v['C']}
        acstart={(r,a):v for (r,a,b),v in ac.items()};bcstart={(r,a):v for (r,a,b),v in bc.items()}
        lattice_shared=reference&set(acstart)&set(bcstart)
        paired.append({'donor':donor,'assay':g.assay.iloc[0],'alpha_prep_id':preps['alpha'],'beta_prep_id':preps['beta'],
            'n_alpha_intervals':len(ac),'n_beta_intervals':len(bc),'n_shared_intervals':len(shared),
            'n_union_intervals':len(un),'n_both_coverage_ge10':sum(ac[k]>=10 and bc[k]>=10 for k in shared),
            'pct_union_shared':len(shared)/len(un)*100 if un else np.nan,
            'n_reference_CpGs':len(reference),'n_reference_CpGs_shared_Cstart':len(lattice_shared),
            'n_reference_CpGs_both_coverage_ge10_Cstart':sum(acstart[k]>=10 and bcstart[k]>=10 for k in lattice_shared)})
    write_tsv(pd.DataFrame(paired),out/'paired_donor_metrics.tsv')
    if independent:write_tsv(pd.DataFrame(independent).sort_values(['url','region_id']),out/'independent_decoder_comparisons.tsv')
    save_json(out/'acquisition_summary.json',{'status':'PASS','tracks':len(tracks),'preparations':len(prep_meta),
        'donors':tracks.donor.nunique(),'regions':len(regions),'reference_CpGs':len(sites),
        'new_network_bytes_this_run':budget.network_bytes-before,'cumulative_network_bytes':budget.network_bytes,
        'total_limit_bytes':budget.maximum,'per_file_limit_bytes':budget.per_file,'offline':args.offline,
        'independent_decoder_comparisons':len(independent),'sources':sorted(network,key=lambda x:x['url']),
        'workers':args.workers,'acquisition_status':'decoded_transport_PASS; semantic eligibility is a separate QC decision'})

if __name__=='__main__':main()
