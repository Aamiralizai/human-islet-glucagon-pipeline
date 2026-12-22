import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from release_inputs import donor_role
from common import *
import json,hashlib
from statsmodels.stats.multitest import multipletests
def main():
 F=pd.read_csv(P/'donor_features_and_manifest.tsv',sep='\t').set_index('donor');J=F[F.primary_eligible].copy()
 D=pd.read_csv(R/'data_derived/donors.tsv',sep='\t').set_index('donor');D['male']=D.sex.map({'Male':1.,'Female':0.})
 L=pd.read_csv(R/'code/data/processed/perifusion_long.tsv.gz',sep='\t')
 inputs=[R/'data_derived/donors.tsv',R/'code/data/processed/perifusion_long.tsv.gz']+[R/'data_derived'/('donor_effects_censored_'+s+'.tsv') for s in ['Penn_insulin','Penn_glucagon','Vanderbilt_glucagon']]
 save([{'path':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in inputs],'source_hashes_before.tsv')

 cols=['log_IBMX','log_wash','log_KCl'];rows=[];loads=[];boots=[];rng=np.random.default_rng(SEED)
 for tag,j in [('full',J.copy()),('T2D',J[J.group=='T2D'].copy())]:
  j['late_output_pc'],w,ve=pc(j,cols)
  for c,a in zip(cols,w):loads.append(dict(sample=tag,indicator=c,loading=a,variance_fraction=ve,n=len(j)))
  for cov,label in [(COV,'clinical'),(COV+['late_output_pc'],'clinical + late output'),(COV+['late_output_pc','log_basal'],'+ late output + basal')]:rows.append(model(j,'log_aa_increment',cov,label=tag+' '+label))
  rows.append(model(j,'late_output_pc',label=tag+' late output vs HbA1c'))
  matched=j.dropna(subset=['ln_content']);rows.append(model(matched,'log_aa_increment',COV+['ln_content','late_output_pc'],label=tag+' content + late output'))
  draw=[]
  for _ in range(B):
   t=j.iloc[rng.integers(len(j),size=len(j))].copy();t['late_output_pc']=pc(t,cols)[0]
   a=olscoef(t,'log_aa_increment',COV);b=olscoef(t,'log_aa_increment',COV+['late_output_pc']);draw.append([a,b,b-a])
  a=np.asarray(draw)
  for k,name in enumerate(['clinical','late_output_adjusted','change_after_adjustment']):boots.append(dict(sample=tag,model=name,n=len(j),valid_draws=int(np.isfinite(a[:,k]).sum()),boot_ci_low=np.nanquantile(a[:,k],.025),boot_ci_high=np.nanquantile(a[:,k],.975),boot_median=np.nanmedian(a[:,k])))
  if tag=='full':J['late_output_pc']=j.late_output_pc
 save(rows,'topic1_shared_output_models.tsv');save(loads,'topic1_component_loadings.tsv');save(boots,'topic1_paired_refitted_component_bootstrap.tsv');save(J.reset_index(),'topic1_donor_features.tsv')
 print('Topic 1',pd.DataFrame(rows)[['analysis','n','beta','p']].to_string(index=False),flush=True)

 E=pd.read_csv(R/'data_derived/donor_effects_censored_Vanderbilt_glucagon.tsv',sep='\t');v=L[(L.lab=='Vanderbilt')&(L.hormone=='glucagon')];V=D.loc[D.index.isin(E.donor)&D.group.isin(['control','T2D'])].copy()
 raw=v.pivot(index='donor',columns='fraction',values='value');pct=v.pivot(index='donor',columns='fraction',values='value_pct_content')
 labels=v[v.donor.isin(V.index)&v.fraction.between(1,21)][['donor','fraction','stimulus']];save(labels,'topic2_protocol_labels.tsv')
 V['recorded_covariates_complete']=V[COV].notna().all(axis=1);V['standard_protocol']=~V.index.isin([donor_role('short_protocol')])
 for scale,x in [('raw',raw),('pct',pct)]:
  V[scale+'_basal']=x[range(1,4)].mean(axis=1)
  for lag in [0,1,2]:
   V[f'{scale}_high_lag{lag}']=x[range(4+lag,14+lag)].mean(axis=1)
   V[f'{scale}_return_lag{lag}']=x[range(14+lag,21+lag)].mean(axis=1)
   V[f'{scale}_deficit_lag{lag}']=V[f'{scale}_return_lag{lag}']-V[scale+'_basal']
  V[scale+'_rebound']=V[scale+'_return_lag1']-V[scale+'_high_lag1']
  V[scale+'_early_deficit']=x[range(15,18)].mean(axis=1)-V[scale+'_basal'];V[scale+'_late_deficit']=x[range(19,22)].mean(axis=1)-V[scale+'_basal']
  V[scale+'_deficit_end_excluded']=x[range(15,21)].mean(axis=1)-V[scale+'_basal']
 save(V.reset_index(),'topic2_donor_features.tsv');A=V[V.recorded_covariates_complete&V.standard_protocol].copy();rows=[];boot=[]
 for tag,j in [('full',A),('T2D',A[A.group=='T2D'])]:
  for scale in ['pct','raw']:
   for y in [f'{scale}_deficit_lag1',f'{scale}_rebound',f'{scale}_early_deficit',f'{scale}_late_deficit',f'{scale}_deficit_lag0',f'{scale}_deficit_lag2',f'{scale}_deficit_end_excluded']:
    rows.append(model(j,y,label=tag+' clinical'))
   rows.append(model(j,f'{scale}_return_lag1',COV+[f'{scale}_basal',f'{scale}_high_lag1'],label=tag+' return conditional on basal and high'))
  boot.append(dict(analysis=tag+' primary recovery',**bootstrap(j,'pct_deficit_lag1',COV)))
 usual=V[V.standard_protocol].copy();usual['isolation_year']=usual.isolation_year.fillna(D.isolation_year.median());rows.append(model(usual,'pct_deficit_lag1',label='median-filled year, standard protocol'))
 rows.append(model(V[V.recorded_covariates_complete],'pct_deficit_lag1',label='include shortened challenge'))
 loo=[]
 for dn in A.index:loo.append(dict(excluded_donor=dn,**model(A.drop(index=dn),'pct_deficit_lag1',label='primary leave-one-out')))
 save(rows,'topic2_recovery_models.tsv');save(boot,'topic2_recovery_bootstrap.tsv');save(loo,'topic2_recovery_influence.tsv')
 print('Topic 2',pd.DataFrame(rows)[['analysis','outcome','n','beta','p']].to_string(index=False),flush=True)

 V['log_IBMX']=np.log(raw[range(22,25)]+3.0029088100750143).mean(axis=1);V['log_wash']=np.log(raw[range(35,42)]+3.0029088100750143).mean(axis=1);V['log_KCl']=np.log(raw[range(42,45)]+3.0029088100750143).mean(axis=1)
 ids=J.index.intersection(V.index[V.recorded_covariates_complete&V.standard_protocol]);c=J.loc[ids,cols].add_prefix('Penn_').join(V.loc[ids,cols].add_prefix('Vand_')).dropna()
 c['Penn_pc']=pc(c,['Penn_'+k for k in cols])[0];c['Vand_pc']=pc(c,['Vand_'+k for k in cols])[0]
 save(c.reset_index(),'topic1_crosslab_reference_donors.tsv');cr=[]
 for name,a,b in [('late_pc','Penn_pc','Vand_pc')]+[(k,'Penn_'+k,'Vand_'+k) for k in cols]:
  rho,p=stats.spearmanr(c[a],c[b]);r,p2=stats.pearsonr(c[a],c[b]);cr.append(dict(indicator=name,n=len(c),spearman=rho,spearman_p=p,pearson=r,pearson_p=p2))
 save(cr,'topic1_crosslab_reference_concordance.tsv')

 i=L[(L.lab=='Penn')&(L.hormone=='insulin')];iv=i.pivot(index='donor',columns='fraction',values='value');ie=pd.read_csv(R/'data_derived/donor_effects_censored_Penn_insulin.tsv',sep='\t');iv=iv.loc[iv.index.intersection(ie.donor)]
 wins={'basal':(1,12),'AA':(14,43),'low':(45,63),'high':(65,83),'wash':(105,123),'KCl':(125,140)}
 ins=pd.DataFrame(index=iv.index)
 for name,(a,b) in wins.items():ins[name]=np.log(iv[range(a,b+1)].interpolate(axis=1,limit_direction='both')+.012847).mean(axis=1)
 T=J.join(ins.add_prefix('ins_'),how='inner');rows=[];boot=[]
 for st,a,b in [('AA','AA','basal'),('glucose','high','low'),('KCl','KCl','wash')]:
  T['ins_'+st]=T['ins_'+a]-T['ins_'+b];T['gcg_'+st]=T['log_'+a]-T['log_'+b]
  q=T.dropna(subset=['ins_'+st,'gcg_'+st]+COV).copy();q['ins_z']=(q['ins_'+st]-q['ins_'+st].mean())/q['ins_'+st].std();q['hb_c']=q.hba1c-q.hba1c.mean();q['interaction']=q.ins_z*q.hb_c
  for label,cov in [('clinical',COV+['ins_z','interaction']),('late_output_adjusted',COV+['ins_z','interaction','late_output_pc'])]:
   for term,sc in [('interaction',PER10),('ins_z',1.)]:rows.append(model(q,'gcg_'+st,cov,term,sc,label=st+' '+label))
  boot.append(dict(stimulus=st,term='interaction',**bootstrap(q,'gcg_'+st,COV+['ins_z','interaction'],term='interaction')))

  for tag,z in [('control',q[q.group=='control']),('T2D',q[q.group=='T2D'])]:rows.append(model(z,'gcg_'+st,COV+['ins_z'],term='ins_z',scale=1.,label=st+' '+tag+' coordination'))
 rr=pd.DataFrame(rows);rr['q_BH_interactions']=np.nan
 mask=rr.analysis.isin([x+' clinical' for x in ['AA','glucose','KCl']])&(rr.term=='interaction');rr.loc[mask,'q_BH_interactions']=multipletests(rr.loc[mask,'p'],method='fdr_bh')[1]
 save(rr,'topic3_coordination_models.tsv');save(boot,'topic3_interaction_bootstrap.tsv');save(T.reset_index(),'topic3_matched_hormone_features.tsv')
 print('Topic 3',rr[mask][['analysis','n','beta','p','q_BH_interactions']].to_string(index=False),flush=True)

 fig,ax=plt.subplots(1,3,figsize=(13.5,3.8))
 t=pd.read_csv(O/'topic1_shared_output_models.tsv',sep='\t');t=t[t.analysis.isin(['full clinical','full clinical + late output','T2D clinical','T2D clinical + late output'])]
 for k,r in enumerate(t.itertuples()):ax[0].errorbar(r.beta,k,xerr=[[r.beta-r.ci_low],[r.ci_high-r.beta]],fmt='o',color='#246981')
 ax[0].set_yticks(range(len(t)),t.analysis.str.replace('clinical','').str.strip());ax[0].axvline(0,c='gray',lw=1);ax[0].set_xlabel('AA slope per 10 mmol/mol HbA1c')
 for g,col in [('control','#2878A2'),('T2D','#C35A36')]:
  z=A[A.group==g];ax[1].scatter(z.hba1c,z.pct_deficit_lag1,c=col,s=21,label=g,alpha=.7)
 ax[1].axhline(0,c='gray',lw=1);ax[1].set(xlabel='HbA1c (%)',ylabel='Return minus basal (% content/min)');ax[1].legend(frameon=False)
 rr=rr[mask]
 for k,r in enumerate(rr.itertuples()):ax[2].errorbar(r.beta,k,xerr=[[r.beta-r.ci_low],[r.ci_high-r.beta]],fmt='o',color='#246981')
 ax[2].set_yticks(range(3),['AA','Glucose','KCl']);ax[2].axvline(0,c='gray',lw=1);ax[2].set_xlabel('Coordination change per 10 mmol/mol')
 fig.tight_layout();figsave(fig,'figure1_physiological_tests')
if __name__=='__main__':main()
