import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from release_inputs import donor_role
from context import *
import io,zipfile,re
def clinical():
 F,J=frozen();D=source_donors();L=read(R/'code/data/processed/perifusion_long.tsv.gz');P=read(R/'data_derived/donor_phenotypes.tsv').set_index('donor');E=read(R/'data_derived/donor_effects_censored_Penn_glucagon.tsv').set_index('donor');V=read(R/'data_derived/donor_effects_censored_Vanderbilt_glucagon.tsv').set_index('donor')
 save(J.reset_index(),'primary_donor_whitelist.tsv');rows=[]
 for g,d in [('control',J[J.group=='control']),('T2D',J[J.group=='T2D']),('all',J)]:
  for c in ['age','bmi','hba1c','viability','cold_ischemia_h']:
   x=d[c].dropna();rows.append(dict(sample=g,variable=c,n=len(x),mean=x.mean(),SD=x.std(),median=x.median(),min=x.min(),max=x.max()))
  rows.append(dict(sample=g,variable='male',n=len(d),mean=d.male.mean(),SD=np.nan,median=np.nan,min=np.nan,max=np.nan))
 save(rows,'T01_primary_characteristics.tsv')

 rows=[]
 for tag,d in [('all',J),('T2D',J[J.group=='T2D']),('control',J[J.group=='control'])]:
  for y in ['canonical_aa','log_aa_increment','raw_aa_increment','aa_increment_AUC_pg_per100islets','log_early_increment','log_late_increment','log_early_minus_late_increment','pct_aa_increment']:
   rows.append(fit(d,y,label=tag))
  for extra,name in [(['ln_content'],'content'),(['viability','cold_ischemia_h'],'quality'),(['alpha_frac_hist'],'alpha composition')]:
   q=d.dropna(subset=extra)
   for cov,modelname in [(COV,'matched clinical'),(COV+extra,'adjusted')]:rows.append(fit(q,'log_aa_increment',cov,label=tag+' '+name+' '+modelname))
 q=J.copy();q['Hb_by_male']=(q.hba1c-q.hba1c.mean())*q.male;rows.append(fit(q,'log_aa_increment',COV+['Hb_by_male'],'Hb_by_male',label='formal sex modification'))
 q['T2D']=(q.group=='T2D').astype(float);rows.append(fit(q,'log_aa_increment',COV+['T2D'],label='adjust diagnosis'))
 save(rows,'T02_primary_and_matched_sensitivities.tsv')
 strict=J.loc[~D.reindex(J.index).year_was_imputed];save([fit(strict,'log_aa_increment',label='recorded isolation year only'),fit(strict,'canonical_aa',label='recorded isolation year only')],'T02_recorded_year_only.tsv')

 rows=[];ps='gls_Glucose suppression (3 to 16.7 mM)';vs='gls_Glucose suppression (5.6 to 16.7 mM)'
 for lab,ef,sup,windows in [('Penn',E,ps,['basal','AA','AA+G3','AA+G16.7','IBMX','wash','KCl']),('Vanderbilt',V,vs,['basal','G16.7','rec1','IBMX','rec2','Epi','rec3','KCl','rec4'])]:
  q=ef.join(D[['group','year_was_imputed']+COV]);q=q[q.group.isin(['control','T2D'])].dropna(subset=COV)
  if lab=='Vanderbilt':q=q[~q.year_was_imputed].drop(index=donor_role('short_protocol'),errors='ignore')
  assert np.allclose(q[['gls_'+k for k in windows]].mean(1),q.gls_capacity)
  for y in [sup,'gls_capacity']:rows.append(dict(protocol=lab,**fit(q,y,label='separate protocol; no pooled estimand')))
  save(q.reset_index(),'cohort_'+lab+'_clinical_manifest.tsv')

 with zipfile.ZipFile(R/'data_external/incoming/MOESM4.zip') as zz:
  b=zz.read('Source Data files/Source Data New Fig.2.xlsx');wb=pd.read_excel(io.BytesIO(b),sheet_name='Processed data');cur=pd.read_excel(io.BytesIO(b),sheet_name='N=299_perifusion_GCG_IEQ')
 wb=wb.rename(columns={wb.columns[0]:'rrid',wb.columns[1]:'age',wb.columns[2]:'sex',wb.columns[3]:'hba1c',wb.columns[4]:'bmi'});wb.rrid=wb.rrid.astype(str).str.replace('RRID:','',regex=False);wb['male']=wb.sex.map({'Male':1.,'Female':0.})
 for c in ['age','hba1c','bmi']:wb[c]=pd.to_numeric(wb[c],errors='coerce')
 curveids={str(c).replace('RRID:','') for c in cur.columns[1:]};ii=wb[wb.rrid.isin(curveids)].dropna(subset=['age','hba1c','bmi','male']).copy();ic=['hba1c','age','male','bmi']
 for c in ['GCG-G 16.7-II','GCG-G 16.7-AUC (pg/IEQ)','GCG-basal (pg/IEQ)','GCG-G 16.7 + IBMX 100-AUC (pg/IEQ)']:
  ii[c]=pd.to_numeric(ii[c],errors='coerce');rows.append(dict(protocol='IIDP source workbook with curves',**fit(ii,c,ic,label='published trait; separate protocol')))
 sep=pd.DataFrame(rows);sep['q_BH_protocol']=sep.groupby('protocol').p.transform(bh);save(sep,'T06_separate_protocol_estimates.tsv');save(ii[['rrid','age','male','hba1c','bmi']].reset_index(drop=True),'cohort_IIDP_clinical_manifest.tsv')
 pi=read(R/'data_external/pankbase/iidp_traits.tsv');iidpc=read(R/'data_external/incoming/iidp_donor_covariates.tsv');pennids=set(J.index);vclinical=read(O/'tables/cohort_Vanderbilt_clinical_manifest.tsv');vids=set(vclinical.donor);rrids=set(D.rrid.dropna().str.replace('RRID:','',regex=False));cohort=dict(Penn_model=len(E),Penn_primary=len(J),Penn_year_imputed=int(D.reindex(J.index).year_was_imputed.sum()),Vanderbilt_archived_model=len(V),Vanderbilt_primary_standard_recorded=len(vids),shared_primary_HPAP=len(pennids&vids),IIDP_source_rows=len(wb),IIDP_source_unique_RRID=wb.rrid.nunique(),IIDP_curves=len(curveids),IIDP_clinical_complete=len(ii),IIDP_PanKbase_trait_rows=len(pi),IIDP_stored_covariate_rows=len(iidpc),IIDP_HPAP_explicit_RRID_overlap=sorted(curveids&rrids),IIDP_HbA1c_range=[float(ii.hba1c.min()),float(ii.hba1c.max())],IIDP_workbook_sha256=hashlib.sha256(b).hexdigest())
 jsonsave(cohort,'cohort_counts.json');print('cohorts',cohort,flush=True)

 q=J.copy();q['model_suppression']=E[ps];q['observed_AA']=q.log_aa_increment;q['observed_suppression']=q.log_suppression_increment
 conv={'conventional_II':('Penn | glucagon | conventional G16.7 II',-1),'conventional_AA_SI':('Penn | glucagon | conventional AA SI',1),'conventional_AA_AUC':('Penn | glucagon | conventional AA AUC',1),'conventional_low_AUC':('Penn | glucagon | conventional AA+G3 AUC',1)}
 for name,(c,s) in conv.items():q[name]=s*P[c].reindex(q.index)
 ys=['model_suppression','observed_AA','observed_suppression']+list(conv);q=q.dropna(subset=ys+COV);draw=np.full((B,len(ys)),np.nan);rng=np.random.default_rng(SEED)
 for b in range(B):
  t=q.iloc[rng.integers(len(q),size=len(q))]
  for k,y in enumerate(ys):draw[b,k]=coef(t,y)/t[y].std()
 rr=[]
 for k,y in enumerate(ys):
  r=fit(q,y,scale=PER10/q[y].std(),label='paired common donor comparison');delta=np.abs(draw[:,k])-np.abs(draw[:,0]);rr.append(dict(measure=y,**r,delta_abs_vs_model=abs(r.get('beta',np.nan))-abs(fit(q,'model_suppression',scale=PER10/q.model_suppression.std()).get('beta',np.nan)),paired_ci_low=np.nanquantile(delta,.025),paired_ci_high=np.nanquantile(delta,.975),paired_p=min(1,2*min(np.mean(delta<=0),np.mean(delta>=0)))))
 rr=pd.DataFrame(rr);rr['q_association']=bh(rr.p);rr['q_comparison']=bh(rr.paired_p);save(rr,'T10_paired_method_associations.tsv');save(q.reset_index(),'paired_comparison_donors.tsv');paired_n=len(q)

 ex=read(R/'data_external/pankbase/hpap_alpha_expression.tsv').set_index('donor');ca=read(I/'CACNA1C_restored_expression.tsv').set_index('donor');ex['CACNA1C']=ca.CACNA1C.reindex(ex.index);genes=list(ex.columns)
 q=J.join(ex,how='inner');q['legacy_low']=E['gls_AA+G3']-E.gls_capacity;mr=[]
 for outcome in ['log_aa_increment','canonical_aa','legacy_low']:
  for gene in genes:
   t=q.dropna(subset=[gene,outcome]).copy();t['expression_z']=(t[gene]-t[gene].mean())/t[gene].std();t['outcome_z']=(t[outcome]-t[outcome].mean())/t[outcome].std();mr.append(dict(phenotype=outcome,gene=gene,**fit(t,'outcome_z',COV+['expression_z'],'expression_z',1,label='corrected gene and outcome SD')))
 mr=pd.DataFrame(mr);mr['q_BH']=mr.groupby('phenotype').p.transform(bh);save(mr,'T07_sorted_alpha_expression_corrected.tsv');save(q.reset_index(),'sorted_alpha_matched_donors.tsv')
 print('molecular genes',len(genes),'matched',len(q),'min q',mr.groupby('phenotype').q_BH.min().to_dict(),flush=True)

 modality_sets={'Penn_primary':set(J.index),'Penn_T2D':set(J.index[J.group=='T2D']),'Vanderbilt_primary':vids,'sorted_alpha':set(q.index)};ar=[]
 for modality,fn in [('calcium','results/tables/extension/calcium_features.tsv'),('oxygen','results/tables/oxygen_features.tsv')]:
  a=read(R/fn);a=a.set_index('donor');cols=[c for c in a if pd.api.types.is_numeric_dtype(a[c])];print(modality,'features',cols,flush=True)

  wanted=cols if modality=='calcium' else [c for c in ['basal','aam_response','glucose_3_response','glucose_16_response','spare_capacity','maximal'] if c in cols]
  if modality=='oxygen' and 'usable' in a:a=a[a.usable.astype(bool)]
  for c in wanted:
   t=J.join(a[[c]],how='inner',rsuffix='_aux').dropna(subset=[c,'log_aa_increment']);
   if len(t)<15 or t[c].std()==0:continue
   t['feature_z']=(t[c]-t[c].mean())/t[c].std();t['AA_z']=(t.log_aa_increment-t.log_aa_increment.mean())/t.log_aa_increment.std();ar.append(dict(modality=modality,feature=c,**fit(t,'AA_z',COV+['feature_z'],'feature_z',1,label='matched AA endpoint; whole-islet measurement')))
   if c==wanted[0]:modality_sets[modality]=set(t.index)
 ar=pd.DataFrame(ar)
 if len(ar):ar['q_BH']=ar.groupby('modality').p.transform(bh)
 save(ar,'T08_whole_islet_modalities_AA.tsv')
 sc=read(I/'molecular_donor_features_annotated_alpha.tsv');modality_sets['single_cell_alpha']=set(sc.donor)
 save([dict(modality1=a,modality2=b,n_shared=len(v&modality_sets[b])) for a,v in modality_sets.items() for b in modality_sets],'T05_modality_donor_overlap.tsv')
 for n,s in modality_sets.items():save(pd.DataFrame({'donor':sorted(s)}),'modality_'+n+'_donors.tsv')

 H=read(I/'topic3_matched_hormone_features.tsv').set_index('donor');hr=[];inter=[]
 for out,ins in [('log_aa_increment','ins_AA'),('log_early_increment','ins_early')]:
  if ins=='ins_early':
   il=L[(L.lab=='Penn')&(L.hormone=='insulin')].pivot(index='donor',columns='fraction',values='value');H[ins]=np.log(il[range(14,19)].interpolate(axis=1,limit_direction='both')+.012847).mean(1)-np.log(il[range(1,13)].interpolate(axis=1,limit_direction='both')+.012847).mean(1)
  for tag,extra in [('all',[]),('quality',['viability','cold_ischemia_h']),('composition',['alpha_frac_hist']),('content',['ln_content'])]:
   t=H.dropna(subset=[ins,out]+COV+extra).copy();t['ins_z']=(t[ins]-t[ins].mean())/t[ins].std()
   for name,cov in [('demographics',[c for c in COV if c!='hba1c']+['ins_z']),('plus HbA1c',COV+['ins_z']),('plus matched quality',COV+['ins_z']+extra)]:hr.append(dict(hormone_endpoint=out,sample=tag,**fit(t,out,list(dict.fromkeys(cov)),'ins_z',1,label=name)))
  for quality in ['viability','cold_ischemia_h','alpha_frac_hist']:
   t=H.dropna(subset=[ins,out,quality]+COV).copy();t['ins_z']=(t[ins]-t[ins].mean())/t[ins].std();t['quality_z']=(t[quality]-t[quality].mean())/t[quality].std();t['interaction']=t.ins_z*t.quality_z;inter.append(dict(hormone_endpoint=out,quality=quality,**fit(t,out,COV+['ins_z','quality_z','interaction'],'interaction',1,label='formal quality modification')))
 save(hr,'T09_matched_hormone_models.tsv');inter=pd.DataFrame(inter);inter['q_BH']=bh(inter.p);save(inter,'T09_quality_interactions.tsv');save(H.reset_index(),'hormone_release_donors.tsv')

 floorrows=[]
 for mult in [0.,.5,1.]:
  hh=H.copy()
  for hormone,offset in [('glucagon',2.),('insulin',.012847)]:
   ll=L[(L.lab=='Penn')&(L.hormone==hormone)];vv=ll.pivot(index='donor',columns='fraction',values='value').reindex(H.index);cc=ll.pivot(index='donor',columns='fraction',values='censored').reindex(H.index).infer_objects(copy=False).fillna(False).astype(bool)
   for a,b in [(1,12),(14,43)]:vv[list(range(a,b+1))]=vv[list(range(a,b+1))].interpolate(axis=1,limit_direction='both')
   vv=vv.mask(cc,vv*mult);hh[hormone+'_AA']=np.log(vv[range(14,44)]+offset).mean(1)-np.log(vv[range(1,13)]+offset).mean(1)
  hh['ins_z']=(hh.insulin_AA-hh.insulin_AA.mean())/hh.insulin_AA.std();floorrows.append(dict(flag_multiplier=mult,**fit(hh,'glucagon_AA',COV+['ins_z'],'ins_z',1,label='same floor rule on both hormones')))
 save(floorrows,'T09_hormone_floor_sensitivity.tsv')

 archived=read(R/'data_derived/perifusion_runs.tsv');allowed=set(archived.loc[(archived.lab=='Penn')&(archived.hormone=='glucagon')&archived.usable,'donor']);legacy=[]
 for hormone in ['glucagon','insulin']:
  aa=L[(L.lab=='Penn')&(L.hormone==hormone)].pivot(index='donor',columns='fraction',values='value');z=np.log(aa.clip(lower=1e-6));legacy.append((z[range(14,17)].mean(1)-z[range(8,13)].mean(1)).rename(hormone))
 old=pd.concat(legacy,axis=1).join(D[['group']+COV]);old=old[old.index.isin(allowed)&old.group.isin(['control','T2D'])].dropna(subset=['glucagon','insulin']+COV)
 save([dict(donor=dn,primary_frozen_GCG=dn in J.index,new_matched_hormones=dn in H.index,historical_raw_early_hormones=dn in old.index) for dn in sorted(set(J.index)|set(H.index)|set(old.index))],'hormone_cohort_reconciliation.tsv');jsonsave(dict(primary_frozen_GCG=len(J),new_matched_hormones=len(H),historical_raw_early_hormones=len(old),historical_only=sorted(set(old.index)-set(J.index)),primary_not_new_matched=sorted(set(J.index)-set(H.index)),reason='Historical raw early summaries used the archived usable-run manifest, log(value) without offset, basal8-12/early14-16, and did not require membership in both frozen fitted hormone cohorts. Revised matched analyses use the frozen GCG primary cohort and archived insulin model membership, log(value+fixed offset), and harmonized windows.'),'hormone_cohort_reconciliation.json')
 jsonsave(dict(primary_n=len(J),sorted_genes=len(genes),sorted_primary_n=len(q),hormone_n=len(H),paired_comparison_n=paired_n), 'clinical_stage_summary.json')
 print('Clinical corrections complete',flush=True)
if __name__=='__main__':clinical()
