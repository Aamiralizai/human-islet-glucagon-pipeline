"""Marker-only inference from retained validated records; never read AA or BIO values."""
import sys
sys.dont_write_bytecode=True
from acquire_reference_sources import BASE
from prepare_reference_data import sha,write_json
from mixture_inference import load_v3,bootstrap_models,infer_one
import argparse,csv,gzip,hashlib,json
from pathlib import Path
import numpy as np

def read(p):
    with p.open(encoding='utf-8') as f:return list(csv.DictReader(f,delimiter='\t'))
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args()
    phase=BASE.parent;source=(phase/args.input).resolve();out=(BASE/args.output).resolve()
    assert source.is_relative_to(phase.resolve()) and out.is_relative_to(BASE.resolve());out.mkdir(parents=True,exist_ok=True)
    model=load_v3();marker_ids=list(model['marker_ids']);marker_lookup={m:i for i,m in enumerate(marker_ids)}
    lattice=read(BASE/'validation_v3/markers_final_v3_cpg_lattice.tsv')
    keys={(r['marker_id'],r['chrom'],int(r['c_start0']),int(r['g_start0'])+1):(marker_lookup[r['marker_id']],int(r['marker_CpG_offset'])) for r in lattice}
    assert len(keys)==2800
    manifest=read(source/'track_manifest_used.tsv');preps={};signals={}
    for track in manifest:
        prep=track['prep_id'];preps[prep]={k:track[k] for k in ['donor','cell_type','assay','prep_id']}
        key=hashlib.sha256(track['url'].encode()).hexdigest()[:20];raw={}
        with gzip.open(source/'records'/(key+'.tsv.gz'),'rt',encoding='utf-8') as f:
            for row in csv.DictReader(f,delimiter='\t'):
                if row['region_id'] not in marker_lookup:continue
                k=(row['region_id'],row['chrom'],int(row['start0']),int(row['end0']))
                assert k in keys and k not in raw,'Unexpected/duplicated marker interval'
                value=float(row['value']);assert np.isfinite(value)
                if track['signal']=='methylation fraction':assert 0<=value<=1
                else:assert track['signal']=='coverage' and value>=0
                raw[k]=value
        assert (prep,track['signal']) not in signals;signals[(prep,track['signal'])]=raw
    names=sorted(preps);F=np.full((len(names),280,10),np.nan);C=np.full_like(F,np.nan)
    metadata={r['prep_id']:r for r in read(phase.parent/'Methylation_purity_coverage_pilot_2026-12-16/source_purity/tables/adult_paired_candidate_preparations.tsv')}
    draws,definitions=bootstrap_models(model,n=500,seed=20261216,return_definitions=True)
    np.savez_compressed(out/'shared_bootstrap_definitions_v3.npz',**definitions)
    allboot=np.full((len(names),500,7),np.nan);results=[];flat=[]
    for s,prep in enumerate(names):
        frac=signals[(prep,'methylation fraction')];cov=signals[(prep,'coverage')];assert set(frac)==set(cov),'Marker signal coupling mismatch'
        for k,value in frac.items():i,j=keys[k];F[s,i,j]=value;C[s,i,j]=cov[k]
        result,boot=infer_one(model,F[s],C[s],preps[prep]['cell_type'],draws);result.update(preps[prep])
        published=metadata[prep]['continuous_DNA_UXM_estimated_purity'];result['published_exact_prep_DNA_UXM_estimate']=float(published) if published else None
        if result.get('target_cell_coefficient') is not None and published:
            result['absolute_proxy_UXM_difference_descriptive_only']=abs(result['target_cell_coefficient']-float(published))
        if boot is not None:allboot[s]=boot
        results.append(result);r={**preps[prep],**{k:v for k,v in result.items() if not isinstance(v,(dict,list))}}
        r.update({'reference_fraction_'+g:result['coefficients'].get(g) if result.get('coefficients') else None for g in model['class_labels']});flat.append(r)
        print(prep,'target_reference_fraction',result.get('target_cell_coefficient'),'bounds',result.get('conditional_bootstrap_lower'),result.get('conditional_bootstrap_upper'),flush=True)
    fieldnames=list(dict.fromkeys(k for r in flat for k in r))
    with (out/'preparation_inference_v3.tsv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fieldnames,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(flat)
    write_json(out/'preparation_inference_v3.json',results)
    np.savez_compressed(out/'bootstrap_coefficients_v3.npz',coefficients=allboot,prep_ids=np.array(names),
        donor_ids=np.array([preps[p]['donor'] for p in names]),cell_types=np.array([preps[p]['cell_type'] for p in names]),
        assays=np.array([preps[p]['assay'] for p in names]),class_labels=model['class_labels'])
    np.savez_compressed(out/'marker_input_arrays_v3.npz',fractions=F,coverage=C,prep_ids=np.array(names),marker_ids=model['marker_ids'])
    write_json(out/'INFERENCE_QA.json',{'status':'PASS','tracks':len(manifest),'preparations':len(names),'donors':len({r['donor'] for r in results}),
        'source_manifest_sha256':sha(source/'track_manifest_used.tsv'),'model_sha256':sha(BASE/'validation_v3/mean_reference_model_v3.npz'),
        'all_marker_fraction_coverage_coordinates_equal':True,'only_frozen_purity_marker_rows_used':True,'all_BIO_rows_ignored':True,
        'shared_reference_and_block_bootstrap_across_preparations':True,'bootstrap_draws':500,'no_AA_or_functional_outcomes_read':True,
        'interpretation':'Reference-mixture proxy and conditional uncertainty only; assay×cell transport remains a separate gate.'})
    print('Marker-only target inference complete; no AA analysis.')
if __name__=='__main__':main()
