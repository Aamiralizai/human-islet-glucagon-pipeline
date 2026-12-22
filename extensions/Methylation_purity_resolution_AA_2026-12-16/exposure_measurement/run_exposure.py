"""Produce frozen-cohort enhancer measurements without functional data access."""
import sys
sys.dont_write_bytecode=True
import json,argparse
from pathlib import Path
from datetime import datetime,timezone
import measurement_core as m
import numpy as np
import pandas as pd

SOURCE_MAP={'Pancreas-Alpha':'uxm.alpha','Pancreas-Beta':'uxm.beta','Pancreas-Delta':'uxm.delta',
            'Pancreas-Acinar':'uxm.acinar','Pancreas-Duct':'uxm.ductal',
            'Endothelium':'uxm.endo','Blood-Mono+Macro':'uxm.mono.macro'}
SOURCE_COMPONENTS_SHA='f30903b612037c7805dc9a2c266aaebca0d26a91b0df8dbf045f730e1e9440cc'

def validate_config(path):
    path=Path(path).resolve();assert path.is_relative_to(m.NEW.resolve())
    config=json.loads(path.read_text())
    assert config['status']=='ROOT_FROZEN_FOR_OUTCOME_FREE_MEASUREMENT' and config['approved_by']=='/root'
    assert config['analysis_branch'] in ('validated_proxy','source13_exploratory')
    donors=config['cohort_donors'];assert donors and len(set(donors))==len(donors)
    if config['analysis_branch']=='source13_exploratory':assert len(donors)<=13
    for key,item in config['inputs'].items():
        p=Path(item['path']).resolve();assert p.is_file() and p.is_relative_to(m.NEW.resolve())
        assert m.sha(p)==item['sha256'],('Input hash mismatch',key)
    if not config.get('synthetic_fixture',False):
        assert config['inputs']['source_components']['sha256']==SOURCE_COMPONENTS_SHA
    acq=Path(config['native_acquisition_path']).resolve();assert acq.is_relative_to(m.NEW.resolve())
    assert m.sha(acq/'acquisition_summary.json')==config['native_summary_sha256']
    assert m.sha(m.BASE/'REFERENCE_MASK_AMENDMENT.json')==config['reference_amendment_sha256']
    panel=json.loads((m.NEW/'aa_design/BIOLOGICAL_PANEL_FREEZE.json').read_text())
    for row in panel['files']:assert m.sha(m.NEW/'aa_design'/row['path'])==row['sha256']
    return config

def load_source(path,preps,donors):
    cols=['donor','cell_type','assay','prep_id','adult_paired_r4_candidate',
          'continuous_DNA_UXM_estimated_purity','exact_sample_purity_link_verified']+list(SOURCE_MAP.values())
    source=pd.read_csv(path,sep='\t',usecols=cols)
    source=source[source.adult_paired_r4_candidate.astype(str).str.lower().eq('true')&source.exact_sample_purity_link_verified.astype(str).str.lower().eq('true')].copy()
    assert not source.prep_id.duplicated().any()
    complete=source.groupby('donor').cell_type.apply(set)
    complete_source_donors=set(complete[complete.apply(lambda x:x=={'alpha','beta'})].index)
    assert len(complete_source_donors)==13
    assert all(k in source for k in SOURCE_MAP.values())
    lookup=source.set_index('prep_id');aliases=[];components={}
    for donor in donors:
        row={'donor':donor}
        for cell in ('alpha','beta'):
            p=preps[preps.donor.eq(donor)&preps.cell_type.eq(cell)].iloc[0]
            value=np.nan
            if p.prep_id in lookup.index:
                s=lookup.loc[p.prep_id]
                assert s.donor==donor and s.cell_type==cell and s.assay==p.assay
                v=np.array([s[SOURCE_MAP[k]] for k in m.CLASSES],float)
                assert np.isfinite(v).all() and ((v>=0)&(v<=1)).all() and abs(v.sum()-1)<2e-5
                value=float(s.continuous_DNA_UXM_estimated_purity)
                assert abs(value-v[0 if cell=='alpha' else 1])<1e-10
                components[(donor,cell)]=v
            row['source_'+cell+'_purity']=value
        aliases.append(row)
    return pd.DataFrame(aliases),components,complete_source_donors

def load_proxy(path,preps,donors):
    table=pd.read_csv(path,sep='\t');assert not table.prep_id.duplicated().any()
    lookup=table.set_index('prep_id');pa=[];pb=[]
    for donor in donors:
        for cell,destination in [('alpha',pa),('beta',pb)]:
            p=preps[preps.donor.eq(donor)&preps.cell_type.eq(cell)].iloc[0]
            r=lookup.loc[p.prep_id]
            assert r.donor==donor and r.cell_type==cell and r.assay==p.assay
            v=np.array([r['reference_fraction_'+k] for k in m.CLASSES],float)
            assert np.isfinite(v).all() and (v>=0).all() and abs(v.sum()-1)<1e-8
            destination.append(v)
    return np.vstack(pa),np.vstack(pb)

def load_proxy_draws(path,preps,donors):
    with np.load(path,allow_pickle=False) as z:
        ids=z['prep_ids'].astype(str).tolist();labels=z['class_labels'].astype(str).tolist()
        assert len(set(ids))==len(ids) and set(labels)==set(m.CLASSES)
        coefficient=np.array(z['coefficients'],float)
        ci=[labels.index(k) for k in m.CLASSES]
        outputs=[]
        for cell in ('alpha','beta'):
            pi=[ids.index(preps[preps.donor.eq(d)&preps.cell_type.eq(cell)].prep_id.iloc[0]) for d in donors]
            outputs.append(coefficient[pi][:,:,ci].transpose(1,0,2))
    for value in outputs:
        assert value.shape==(500,len(donors),7) and np.isfinite(value).all() and (value>=0).all()
        assert np.allclose(value.sum(2),1,atol=1e-8)
    return outputs

def save_scoring(out,name,scored):
    for key,file in [('scores','scores'),('regions','matched_region_reference'),
                     ('region_means','target_regional_means'),('common_mask','common_CpG_mask'),
                     ('all_region_attrition','all64_region_attrition')]:
        scored[key].to_csv(out/(name+'_'+file+'.tsv'),sep='\t',index=False)
    (out/(name+'_QC.json')).write_text(json.dumps(scored['qc'],indent=2)+'\n')

def run(config_path,output):
    config=validate_config(config_path)
    out=Path(output).resolve();assert out.is_relative_to(m.BASE.resolve()) and out!=m.BASE.resolve()
    assert not out.exists() or not any(out.iterdir());out.mkdir(parents=True,exist_ok=True)
    donors=config['cohort_donors']
    design=m.NEW/'aa_design/regions'
    regions=pd.read_csv(design/'biological_regions_v1.tsv',sep='\t')
    sites=pd.read_csv(design/'selected_reference_CpGs_v1.tsv',sep='\t')
    lattice=pd.read_csv(design/'biological_reference_lattice_v1.tsv',sep='\t')
    reference=m.load_reference();m.validate_lattice(reference,lattice)
    observations,preps,native_qa,raw_inputs=m.read_native(config['native_acquisition_path'],donors,lattice)
    native_qa.to_csv(out/'NATIVE_BIOLOGICAL_QA.tsv',sep='\t',index=False)
    preps.to_csv(out/'preparation_metadata.tsv',sep='\t',index=False)
    quality=m.external_quality_mask(reference,sites)
    main=m.score_branch(regions,sites,observations,donors,quality,apply_amendment=True)
    original=m.score_branch(regions,sites,observations,donors,quality,apply_amendment=False)
    save_scoring(out,'amended_primary',main);save_scoring(out,'original454_technical_sensitivity',original)
    report={'completed_utc':datetime.now(timezone.utc).isoformat(),'config_sha256':m.sha(config_path),
            'config':config,'no_functional_fields_loaded':True,'native_record_sources':raw_inputs,
            'primary_measurement':main['qc'],'original454_technical_sensitivity':original['qc'],
            'reference_mask_amendment_sha256':m.sha(m.BASE/'REFERENCE_MASK_AMENDMENT.json')}
    if main['qc']['status']!='PASS':
        report['status']='FAIL_MEASUREMENT_GATE_NO_REPLACEMENT_NO_AA_AUTHORIZATION'
        (out/'EXPOSURE_REPORT.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status']);return
    aliases,source,complete_source_donors=load_source(config['inputs']['source_components']['path'],preps,donors)
    branch=config['analysis_branch']
    if branch=='validated_proxy':
        pa,pb=load_proxy(config['inputs']['point_coefficients']['path'],preps,donors)
        method='New_reference_mean_DNA_mixture_coefficient_not_physical_purity'
    else:
        assert set(donors).issubset(complete_source_donors)
        assert all((d,c) in source for d in donors for c in ('alpha','beta'))
        pa=np.vstack([source[(d,'alpha')] for d in donors]);pb=np.vstack([source[(d,'beta')] for d in donors])
        method='Published_exact_preparation_DNA_UXM_estimate_not_physical_ground_truth'
    score=main['scores'].copy();score['alpha_mixture_fraction']=pa[:,0];score['beta_mixture_fraction']=pb[:,1]
    score=score.merge(aliases,on='donor',validate='one_to_one')
    assert score.donor.tolist()==donors
    assay=preps.groupby('donor').assay.first();score['assay']=score.donor.map(assay)
    score['composition_method']=method;score['source_exact_pair_available']=score.source_alpha_purity.notna()&score.source_beta_purity.notna()
    pmeta=preps.pivot(index='donor',columns='cell_type',values='prep_id')
    score['alpha_prep_id']=score.donor.map(pmeta.alpha)
    score['beta_prep_id']=score.donor.map(pmeta.beta)
    if branch=='source13_exploratory':

        score['alpha_mixture_fraction']=score.source_alpha_purity
        score['beta_mixture_fraction']=score.source_beta_purity
    for k,label in enumerate(m.CLASSES):
        score['alpha_p_'+label]=pa[:,k];score['beta_p_'+label]=pb[:,k]
    rr=m.sample_regional_reference(reference,main);assert rr is not None
    point,centroid=m.composition_point(main,rr,pa,pb)
    score['C_full_composition']=point['C_relative_to_reference_pure_pair']
    score['S_expected_from_full_mixture']=point['S_expected_from_full_mixture']
    score['reference_pure_pair_projection']=point['pure_reference_baseline_projection']
    contribution=main['region_means'].merge(main['regions'][['region_id','matched_mu_alpha','matched_mu_beta','matched_d']],on='region_id',validate='many_to_one')
    den=float(main['regions'].matched_d.to_numpy()@main['regions'].matched_d.to_numpy())
    contribution['E_alpha_contribution']=contribution.matched_d*(contribution.m_alpha-contribution.matched_mu_alpha)/den
    contribution['E_beta_contribution']=contribution.matched_d*(contribution.matched_mu_beta-contribution.m_beta)/den
    contribution['S_contribution']=contribution.matched_d*(contribution.m_beta-contribution.m_alpha)/den
    contribution['reference_axis_contribution']=contribution.matched_d**2/den
    contribution.to_csv(out/'regional_projection_components.tsv',sep='\t',index=False)
    pd.DataFrame(centroid,index=m.CLASSES,columns=main['regions'].region_id).rename_axis('class').to_csv(out/'donor_equal_class_regional_centroids.tsv',sep='\t')
    primary_cols=['donor','S','E_alpha','E_beta','assay','alpha_mixture_fraction','beta_mixture_fraction']
    score[primary_cols+[c for c in score if c not in primary_cols]].to_csv(out/'exposures.tsv',sep='\t',index=False)
    bound_rows,bound_summary=m.bounds_outputs(main,score.alpha_mixture_fraction.to_numpy(),score.beta_mixture_fraction.to_numpy(),'point_estimate_as_purity_assumption')
    summaries=[bound_summary]
    if 'shared_bootstrap_definitions' in config['inputs']:
        if branch=='validated_proxy':
            pad,pbd=load_proxy_draws(config['inputs']['bootstrap_coefficients']['path'],preps,donors)
            draw_scope='Same500shared_reference_donor_family_and_marker_block_draws_for_proxy_p_and_biological_reference;conditional_model_uncertainty_only'
        else:
            pad=np.broadcast_to(pa,(500,)+pa.shape).copy();pbd=np.broadcast_to(pb,(500,)+pb.shape).copy()
            draw_scope='Published_source_p_fixed;500shared_reference_family_draws_change_biological_centroids_only;source_UXM_error_not_estimated'
        cd=m.composition_draws(main,rr,config['inputs']['shared_bootstrap_definitions']['path'],pad,pbd)
        np.savez_compressed(out/'conditional_composition_draws.npz',donors=np.array(donors,dtype=str),
            alpha_mixture_fraction_draws=pad[:,:,0],beta_mixture_fraction_draws=pbd[:,:,1],C_full_composition_draws=cd)
        report['conditional_draws']={'draws':500,'scope':draw_scope,'C_draws_all_finite':bool(np.isfinite(cd).all())}
        if branch=='validated_proxy':
            br,bs=m.bounds_outputs(main,np.quantile(pad[:,:,0],.025,axis=0),np.quantile(pbd[:,:,1],.025,axis=0),'conditional_bootstrap_lower025_as_purity_assumption_not95physicalCI')
            bound_rows+=br;summaries.append(bs)
    else:report['conditional_draws']={'status':'NOT_SUPPLIED_NO_INVENTED_UNCERTAINTY'}
    pd.DataFrame(bound_rows).to_csv(out/'conditional_pure_S_bounds.tsv',sep='\t',index=False)
    report.update(status=('PASS_SYNTHETIC_FIXTURE_ONLY_NOT_MODEL_INPUT' if config.get('synthetic_fixture',False) else 'PASS_OUTCOME_FREE_MEASUREMENT_REQUIRES_ROOT_MODEL_GATE'),
                  composition_reference_scope='36knownsamples;7classdonor_equal_centroids;3OODexcluded;exacttarget-commonCpGs',
                  composition_reference_source_sha256=m.PROFILE_SHA,bounds=summaries)


    if original['qc']['status']=='PASS':
        report['original454_composition_reference_available']=m.sample_regional_reference(reference,original) is not None
    (out/'EXPOSURE_REPORT.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'status':report['status'],'donors':len(donors),'primary_measurement':main['qc']},indent=2))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--config');ap.add_argument('--output');ap.add_argument('--self-test',action='store_true');args=ap.parse_args()
    if args.self_test:
        assert not args.config and not args.output
        from synthetic_checks import main
        main()
    elif args.config and args.output:run(args.config,args.output)
    else:ap.error('Use --self-test, or --config frozen_config.json --output fresh_subfolder')
