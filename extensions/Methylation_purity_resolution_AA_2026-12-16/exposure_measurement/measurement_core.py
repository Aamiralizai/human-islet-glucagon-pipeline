"""Outcome-free native-CpG measurement and composition projection.

No input is read at import. The parent supplies a frozen donor cohort and
completed independently checked native-record acquisition.
"""
import sys
sys.dont_write_bytecode=True
import os,json,gzip,csv,hashlib,importlib.util
from pathlib import Path
BASE=Path(__file__).resolve().parent
NEW=BASE.parent
PROJECT=NEW.parent
def reset_temp():
    for key in ('TMP','TEMP','TMPDIR','MPLCONFIGDIR','PIP_CACHE_DIR','XDG_CACHE_HOME'):
        os.environ[key]=str(BASE/'tmp'/key.lower());Path(os.environ[key]).mkdir(parents=True,exist_ok=True)
reset_temp()
import numpy as np
import pandas as pd
CLASSES=['Pancreas-Alpha','Pancreas-Beta','Pancreas-Delta','Pancreas-Acinar','Pancreas-Duct','Endothelium','Blood-Mono+Macro']
PROFILE_SHA='89b62c484bc7dc91b3d4724d2e0f29a26b89b58b4d89744c8f7e9c160513972f'

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(8*1024**2),b''):h.update(block)
    return h.hexdigest()

def sealed_helpers():
    manifest=json.loads((NEW/'aa_design/DESIGN_RELEASE_MANIFEST.json').read_text())
    hashes={r['path']:r['sha256'] for r in manifest['files']}
    loaded=[]
    for name in ['matched_projection','contamination_bounds']:
        path=NEW/'aa_design'/(name+'.py');assert sha(path)==hashes[path.name]
        spec=importlib.util.spec_from_file_location('sealed_'+name,path)
        module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);loaded.append(module)
    reset_temp()
    return loaded

def load_reference():
    p=NEW/'reference_validation/composition_reference/biological_reference_profiles_v1.npz'
    assert sha(p)==PROFILE_SHA
    with np.load(p,allow_pickle=False) as z:ref={k:np.array(z[k]) for k in z.files}
    assert ref['fractions_cov_ge5'].shape==(39,468)
    known=ref['reference_role'].astype(str)=='known_class'
    assert known.sum()==36 and set(ref['reference_class_labels'][known])==set(CLASSES)
    return ref

def validate_lattice(ref,lattice):
    key=list(zip(ref['region_ids'].astype(str),ref['chromosomes'].astype(str),ref['c_start0'].astype(int)))
    expected=list(zip(lattice.region_id.astype(str),lattice.chrom.astype(str),lattice.c_start0.astype(int)))
    assert len(key)==len(set(key))==468 and set(key)==set(expected)
    return {k:i for i,k in enumerate(key)}

def read_native(acquisition,donors,lattice):
    """Validate every biological native row against all468 genome-reference CpGs."""
    acquisition=Path(acquisition)
    summary=json.loads((acquisition/'acquisition_summary.json').read_text())
    assert summary['status']=='PASS' and summary['fraction_coverage_coordinate_sets_all_equal']
    checks=pd.read_csv(acquisition/'independent_decoder_comparisons.tsv',sep='\t')
    assert checks.exact_match.astype(str).str.lower().eq('true').all()
    tracks=pd.read_csv(acquisition/'track_manifest_used.tsv',sep='\t')
    tracks=tracks[tracks.donor.isin(donors)].copy()
    assert set(tracks.donor)==set(donors)
    keys={(str(r.region_id),str(r.chrom),int(r.c_start0),int(r.end0)) for r in lattice.itertuples()}
    assert len(keys)==468
    region_ids=set(lattice.region_id);rows=[];qa=[];inputs=[];preps=[]
    for prep,t in tracks.groupby('prep_id',sort=True):
        assert len(t)==2 and set(t.signal)=={'coverage','methylation fraction'}
        assert t.donor.nunique()==t.cell_type.nunique()==t.assay.nunique()==1
        first=t.iloc[0];assert first.cell_type in ('alpha','beta')
        signals={}
        for tr in t.itertuples(index=False):
            p=acquisition/'records'/(hashlib.sha256(tr.url.encode()).hexdigest()[:20]+'.tsv.gz')
            data={}
            with gzip.open(p,'rt',encoding='utf-8',newline='') as f:
                for row in csv.DictReader(f,delimiter='\t'):
                    if row['region_id'] not in region_ids:
                        assert not row['region_id'].startswith('BIO_') and row['chrom'] in {'chr1','chr2','chr3'}
                        continue
                    assert row['region_id'] in region_ids
                    key=(row['region_id'],row['chrom'],int(row['start0']),int(row['end0']))
                    assert key in keys and key not in data and key[3]-key[2]==2
                    value=float(row['value']);assert np.isfinite(value) and value>=0
                    if tr.signal=='methylation fraction':assert value<=1
                    data[key]=value
            signals[tr.signal]=data;inputs.append({'path':str(p),'sha256':sha(p),'prep_id':prep,'signal':tr.signal})
        f=signals['methylation fraction'];c=signals['coverage'];assert set(f)==set(c)
        for key,value in f.items():
            rows.append({'donor':first.donor,'cell':first.cell_type,'region_id':key[0],
                         'chrom':key[1],'c_start0':key[2],'fraction':value,'coverage':c[key]})
        qa.append({'prep_id':prep,'donor':first.donor,'cell':first.cell_type,'assay':first.assay,
                   'native_bio_CpGs':len(f),'absent_of468':468-len(f),
                   'fraction_zero_observed':sum(v==0 for v in f.values()),
                   'coverage_ge5':sum(v>=5 for v in c.values()),'all_native_rows_on_genome_lattice':True})
        preps.append({'prep_id':prep,'donor':first.donor,'cell_type':first.cell_type,'assay':first.assay})
    preps=pd.DataFrame(preps)
    assert len(preps)==2*len(donors) and not preps.duplicated(['donor','cell_type']).any()
    assert preps.groupby('donor').cell_type.apply(set).apply(lambda x:x=={'alpha','beta'}).all()
    assert preps.groupby('donor').assay.nunique().eq(1).all()
    return pd.DataFrame(rows),preps,pd.DataFrame(qa),inputs

def external_quality_mask(ref,reference_sites):
    known=ref['reference_role'].astype(str)=='known_class'
    valid=np.isfinite(ref['fractions_cov_ge5'][known]).all(0)&(ref['covered_as_stored'][known]>=5).all(0)
    lookup={(str(r),int(p)):bool(v) for r,p,v in zip(ref['region_ids'],ref['c_start0'],valid)}
    mask=np.array([lookup[(r.region_id,int(r.c_start0))] for r in reference_sites.itertuples()])
    assert len(mask)==454 and mask.sum()==451
    return mask

def score_branch(regions,reference_sites,observations,donors,quality_mask,apply_amendment=True):
    projection,_=sealed_helpers()
    observations=observations.merge(reference_sites[['region_id','c_start0']],
                                    on=['region_id','c_start0'],how='inner',validate='many_to_one')
    if apply_amendment:
        excluded=set(map(tuple,reference_sites.loc[~quality_mask,['region_id','c_start0']].to_numpy()))
        drop=np.array([(r.region_id,r.c_start0) in excluded for r in observations.itertuples()])
        observations.loc[drop,'coverage']=np.nan
    result=projection.matched_projection(regions,reference_sites,observations,donors)
    counts=result['common_mask'].groupby('region_id').common_coverage_pass.agg(['sum','size'])
    attrition=regions[['region_id','direction']].merge(counts,left_on='region_id',right_index=True)
    attrition['retained']=(attrition['sum']>=5)&(attrition['sum']>=np.ceil(.8*attrition['size']))
    result['all_region_attrition']=attrition.rename(columns={'sum':'common_CpGs','size':'original_reference_CpGs'})
    return result

def donor_equal_weights(sample_ids,donor_ids,class_labels):
    sample_ids=np.array(sample_ids).astype(str);donor_ids=np.array(donor_ids).astype(str)
    labels=np.array(class_labels).astype(str);assert len(sample_ids)==len(set(sample_ids))
    w=np.zeros((len(CLASSES),len(sample_ids)))
    for k,label in enumerate(CLASSES):
        use=np.where(labels==label)[0];ds=sorted(set(donor_ids[use]));assert len(ds)>=2
        for donor in ds:
            ix=use[donor_ids[use]==donor];w[k,ix]=1/(len(ds)*len(ix))
    assert np.allclose(w.sum(1),1)
    return w

def sample_regional_reference(ref,scored):
    known=ref['reference_role'].astype(str)=='known_class'
    samples=ref['reference_sample_ids'][known].astype(str)
    fractions=ref['fractions_cov_ge5'][known].astype(float)
    lookup={(str(r),int(p)):i for i,(r,p) in enumerate(zip(ref['region_ids'],ref['c_start0']))}
    common=scored['common_mask'];columns=[]
    for rid in scored['regions'].region_id:
        chosen=common[common.region_id.eq(rid)&common.common_coverage_pass]
        ids=[lookup[(str(r.region_id),int(r.c_start0))] for r in chosen.itertuples()]
        assert len(ids)>=5
        if not np.isfinite(fractions[:,ids]).all():return None
        columns.append(fractions[:,ids].mean(1))
    return {'sample_region_means':np.column_stack(columns),'sample_ids':samples,
            'donor_ids':ref['reference_donor_ids'][known].astype(str),
            'class_labels':ref['reference_class_labels'][known].astype(str)}

def composition_point(scored,regional_reference,palpha,pbeta):
    _,bounds=sealed_helpers()
    r=regional_reference
    w=donor_equal_weights(r['sample_ids'],r['donor_ids'],r['class_labels'])
    centroid=w@r['sample_region_means']
    d=scored['regions'].matched_d.to_numpy(float)
    result=bounds.composition_projection(palpha,pbeta,centroid,d,0,1)
    return result,centroid

def matched_reference_draws(definition_path,regional_reference):
    r=regional_reference
    with np.load(definition_path,allow_pickle=False) as z:
        ids=z['reference_sample_ids'].astype(str).tolist()
        labels=z['class_labels'].astype(str).tolist()
        ix=[ids.index(s) for s in r['sample_ids']]
        ci=[labels.index(s) for s in CLASSES]
        w=z['reference_sample_weights'][:,ci,:][:,:,ix].astype(float)
    assert w.shape==(500,7,36) and np.isfinite(w).all() and (w>=0).all()
    assert np.allclose(w.sum(2),1,atol=1e-12)

    return np.einsum('dcs,sr->dcr',w,r['sample_region_means'])

def composition_draws(scored,regional_reference,definition_path,palpha_draws,pbeta_draws):
    _,bounds=sealed_helpers()
    centroids=matched_reference_draws(definition_path,regional_reference)
    d=scored['regions'].matched_d.to_numpy(float);out=[]
    assert palpha_draws.shape==pbeta_draws.shape==(500,len(scored['scores']),7)
    for k in range(500):
        c=bounds.composition_projection(palpha_draws[k],pbeta_draws[k],centroids[k],d,0,1)
        out.append(c['C_relative_to_reference_pure_pair'])
    return np.vstack(out)

def bounds_outputs(scored,palpha,pbeta,scenario):
    _,module=sealed_helpers()
    ids=scored['scores'].donor.tolist();rids=scored['regions'].region_id.tolist()
    means=scored['region_means']
    ma=means.pivot(index='donor',columns='region_id',values='m_alpha').loc[ids,rids].to_numpy()
    mb=means.pivot(index='donor',columns='region_id',values='m_beta').loc[ids,rids].to_numpy()
    d=scored['regions'].matched_d.to_numpy(float);rows=[]
    for i,donor in enumerate(ids):
        row=module.projection_bounds(ma[i],mb[i],float(palpha[i]),float(pbeta[i]),d)
        row.update(donor=donor,scenario=scenario,p_alpha_assumed_lower=float(palpha[i]),p_beta_assumed_lower=float(pbeta[i]));rows.append(row)
    scalar=module.shared_constant_possible(rows)
    profiles=module.shared_profiles_possible(ma,mb,palpha,pbeta)
    summary={'scenario':scenario,'scalar_common_S_feasibility':scalar,'regional_common_profiles_feasibility':profiles,
             'interpretation':'Conditional model/source-fraction assumptions, not physical-purity95%CI. Scalar intersection only fails to rule out constant S, not proof of constant regional profiles.'}
    return rows,summary
