from context import *
from glucv2.model import WindowModel
from glucv2.censored import CensoredFit,rubin
import time
FR=np.r_[np.arange(1,13),np.arange(14,44)];PH=np.r_[np.zeros(12,int),np.ones(5,int),np.full(12,2),np.full(13,3)];CON=np.array([[-1,5/30,12/30,13/30],[0,1,0,-1.]])
class DiagnosticFit(CensoredFit):
 def fit(self,*args,**kwargs):
  raise RuntimeError('The archived automatic-convergence fit is disabled in this revision; use fit_diagnostic and inspect the saved diagnostics.')
 def imputations(self,n=50):
  f=self.fit_;Om=self.model.Z@f['Sigma']@self.model.Z.T+self.model.noise_cov(f['s2'],f['rho'],f['eta']);_,_,imps=self.estep(Om,self.mu,draws=n);out=[];bad=0;total=0
  for Li in imps:
   off=getattr(self,'working_offset',2.);lower=np.log(off) if off>0 else -np.inf;bad+=int(((Li<lower)&self.M).sum());total+=int(self.M.sum());mu=Li.mean(0);mm=WindowModel(Li-mu,self.frac,self.win);ff=mm.fit('full',th0=f['th']);gls,_,ai=mm.donor_estimates(ff);out.append(dict(gls=gls,Ainv=ai,Sigma=ff['Sigma']))
  self.physical_support_diagnostic=dict(imputed_censored_coordinates=total,draws_below_log_offset=bad,fraction_below_log_offset=bad/total if total else 0.,interpretation='Working Gaussian log(value+2) model has no lower bound at log(2); these draws imply negative back-transformed concentrations. No such draws are observed concentrations; conditional model interpretation is required.')
  return out
 def fit_diagnostic(self,iters,tail=10):
  mu=self.L.mean(0);m=WindowModel(self.L-mu,self.frac,self.win);f=m.fit('full');ths=[];mus=[];covs=[];trace=[]
  for it in range(iters):
   Om=m.Z@f['Sigma']@m.Z.T+m.noise_cov(f['s2'],f['rho'],f['eta']);A,Csum,_=self.estep(Om,mu);mu=A.mean(0);m=WindowModel(A-mu,self.frac,self.win);m.S=(A-mu).T@(A-mu)+Csum;f=m.fit('full',th0=f['th']);ths.append(f['th']);mus.append(mu);covs.append(m.Z@f['Sigma']@m.Z.T+m.noise_cov(f['s2'],f['rho'],f['eta']));trace.append(dict(iteration=it+1,complete_data_expected_loglik=f['loglik'],rho=f['rho'],eta=f['eta'],sigma_trace=float(np.trace(f['Sigma'])),optimizer_converged=bool(f.get('converged',False))))
   if (it+1)%10==0:print('EM',iters,'iteration',it+1,flush=True)
  th=np.mean(ths[-tail:],axis=0);mu=np.mean(mus[-tail:],axis=0);Sig,s2,rho,eta=m.unpack(th,'full');self.mu=mu;self.model=m;self.fit_=dict(kind='full',th=th,Sigma=Sig,s2=s2,rho=rho,eta=eta,mu=mu,converged=False,iterations_completed=iters)
  half=max(2,tail//2);ca=np.mean(covs[-2*half:-half],axis=0);cb=np.mean(covs[-half:],axis=0);diagnostic=dict(relative_covariance_tail_change=float(np.linalg.norm(cb-ca)/np.linalg.norm(ca)),max_mean_curve_tail_change=float(np.max(np.abs(np.mean(mus[-half:],axis=0)-np.mean(mus[-2*half:-half],axis=0)))),mstep_optimizer_success_fraction=float(np.mean([r['optimizer_converged'] for r in trace])),status='fixed MCEM iterations completed; convergence not assumed')
  return trace,diagnostic
def main():
 F,J=frozen();L=read(R/'code/data/processed/perifusion_long.tsv.gz');E=read(R/'data_derived/donor_effects_censored_Penn_glucagon.tsv');g=L[(L.lab=='Penn')&(L.hormone=='glucagon')];v=g.pivot(index='donor',columns='fraction',values='value').loc[E.donor];stored=g.pivot(index='donor',columns='fraction',values='censored').loc[E.donor].infer_objects(copy=False).fillna(False).astype(bool)
 for cols in [range(1,13),range(14,44)]:v[list(cols)]=v[list(cols)].interpolate(axis=1,limit_direction='both')
 Y=np.log(v[FR].values+2);M=stored[FR].values;assert np.isfinite(Y).all();ids=v.index;primix=ids.get_indexer(J.index);subsets={'all':np.arange(len(J)),'T2D':np.where(J.group.eq('T2D'))[0]};rows=[];info=[];all_trace=[];start=time.time()

 for seed,iters in [(17,20),(20261113,40),(20261114,40)]:
  cf=DiagnosticFit(Y,M,Y,FR,PH,seed=seed);trace,diag=cf.fit_diagnostic(iters);all_trace.extend([dict(seed=seed,iterations_requested=iters,**t) for t in trace]);gls,_,_=cf.donor_estimates();features=gls@CON.T
  point=[]
  for sample,ix in subsets.items():
   t=J.iloc[ix].copy()
   for k,name in enumerate(['AA_weighted','early_minus_late']):t['target']=features[primix[ix],k];point.append(dict(sample=sample,target=name,**fit(t,'target',label='conditional completed-data GLS')))
  print('imputation start',seed,'elapsed',round(time.time()-start,1),flush=True)
  imputations=cf.imputations(n=50);ir=[]
  for b,imp in enumerate(imputations):
   ff=imp['gls']@CON.T
   for sample,ix in subsets.items():
    t=J.iloc[ix].copy()
    for k,name in enumerate(['AA_weighted','early_minus_late']):t['target']=ff[primix[ix],k];r=fit(t,'target');ir.append(dict(seed=seed,imputation=b,sample=sample,target=name,beta=r.get('beta',np.nan),variance=r.get('se',np.nan)**2))
  ir=pd.DataFrame(ir);save(ir,f'censor_MI_draws_seed{seed}.tsv')
  for (sample,target),d in ir.groupby(['sample','target']):
   r=rubin(d.beta,d.variance);crit=stats.t.ppf(.975,r['df']);rows.append(dict(seed=seed,iterations=iters,imputations=len(d),sample=sample,target=target,n=len(subsets[sample]),beta=r['estimate'],se=r['se'],ci_low=r['estimate']-crit*r['se'],ci_high=r['estimate']+crit*r['se'],p=r['p'],FMI=r['fmi'],df=r['df']))
  info.append(dict(seed=seed,iterations=iters,n_model=len(ids),n_fractions=len(FR),flagged_cells=int(M.sum()),**diag,physical_support_diagnostic=cf.physical_support_diagnostic,conditional_point_estimates=point));print('finished seed',seed,'elapsed',round(time.time()-start,1),flush=True)
 save(rows,'T04_censoring_MI_seed_stability.tsv');save(all_trace,'censor_M-step_traces.tsv');jsonsave(dict(fits=info,imputation_scope='50 conditional censored-coordinate draws per fit; complete-data covariance re-estimated for every draw; Rubin pools clinical HC3 variances. Not a full nested bootstrap of all sampling/assay uncertainty.',canonical_converged_flag_not_used=True,AA_weights=CON[0].tolist(),elapsed_seconds=time.time()-start),'censoring_fit_diagnostics.json')

 audit=[];alternatives={}
 for (lab,h,dn),d in L.groupby(['lab','hormone','donor']):
  a=(d.conc if lab=='Vanderbilt' else d.value).dropna().round(6);vc=a.value_counts();maxcount=int(vc.max()) if len(vc) else 0;modes=sorted(vc.index[vc.eq(maxcount)].tolist());cands=[float(x) for x in modes if maxcount>=5 and np.mean(a<x)<=.15];floor=min(cands) if cands else np.nan
  audit.append(dict(lab=lab,hormone=h,donor=dn,rounding_digits=6,modal_count=maxcount,n_tied_modes=len(modes),tied_modes=';'.join(map(str,modes)),chosen_inferred_floor=floor,stored_flag_count=int(d.censored.sum()),deterministic_tie_rule='smallest qualifying tied global mode; count>=5, at most15percent below; mark <= threshold'))
  if lab=='Penn' and h=='glucagon':alternatives[dn]=floor
 save(audit,'censor_run_threshold_provenance.tsv')

 explicit=[]
 for p in (R/'code/data/raw/hpap/hpapdata').glob('*/Islet Studies/Islet physiology studies/Perifusions/*_Perifusion_data.csv'):
  a=pd.read_csv(p);mask=pd.to_numeric(a['Time (min)'],errors='coerce').notna()
  for h in ['Glucagon','Insulin']:
   cc=[c for c in a if c.strip().startswith(h+' Release')]
   if cc:explicit.append(dict(donor=p.name.split('_')[0],hormone=h.lower(),source=str(p),n_numeric_rows=int(mask.sum()),explicit_less_than_cells=int(a.loc[mask,cc[0]].astype(str).str.contains('<',regex=False).sum()),source_header=cc[0]))
 save(explicit,'censor_explicit_source_markings.tsv')

 z=J.copy();z['hba1c_tertile']=pd.qcut(z.hba1c,3,labels=['lower','middle','upper'],duplicates='drop');ms=stored.reindex(J.index);counts=[]
 for tag,groupcol in [('diagnosis','group'),('HbA1c tertile','hba1c_tertile')]:
  for group,d in z.groupby(groupcol,observed=True):
   for name,cols in [('basal',range(1,13)),('first3_retained_AA',range(14,17)),('AA',range(14,44))]:
    x=ms.loc[d.index,list(cols)];counts.append(dict(stratification=tag,stratum=group,window=name,n_donors=len(d),donors_flagged=int(x.any(axis=1).sum()),n_fractions=x.size,fractions_flagged=int(x.sum().sum())))
 save(counts,'T03_censor_prevalence.tsv')
 logits=[];probability=[]
 for name,cols in [('basal',range(1,13)),('first3_retained_AA',range(14,17)),('AA',range(14,44))]:
  yy=ms[list(cols)].any(axis=1).astype(int);t=J.assign(any_flag=yy);probability.append(dict(window=name,n_events=int(yy.sum()),**fit(t,'any_flag',label='donor-level linear probability sensitivity')))
  if min(yy.sum(),len(yy)-yy.sum())<10:logits.append(dict(window=name,n=len(J),events=int(yy.sum()),status='too few events for adjusted logistic inference; original fit separated; OR not reported'));continue
  zz=(J[COV]-J[COV].mean())/J[COV].std();xx=sm.add_constant(zz);ff=sm.GLM(yy,xx,family=sm.families.Binomial()).fit(cov_type='HC3');lo,hi=ff.conf_int().loc['hba1c'];sc=PER10/J.hba1c.std();logits.append(dict(window=name,n=len(J),events=int(yy.sum()),OR_per10=np.exp(ff.params.hba1c*sc),ci_low=np.exp(lo*sc),ci_high=np.exp(hi*sc),p=ff.pvalues.hba1c,status='ok; standardized predictors for numerical stability'))
 save(logits,'censor_anyflag_HbA1c_associations.tsv');save(probability,'censor_anyflag_linear_probability.tsv')

 sens=[];qq=v.reindex(J.index)
 for off in [.5,1.,2.,4.,8.]:
  for base,label in [(range(1,13),'basal1-12'),(range(8,13),'basal8-12')]:
   t=J.copy();t['AA']=np.log(qq[range(14,44)]+off).mean(1)-np.log(qq[list(base)]+off).mean(1);sens.append(dict(offset=off,baseline=label,**fit(t,'AA',label='fixed offset/basal sensitivity')))
 for rule in ['stored','deterministic_smallest_mode']:
  flags=ms.reindex(columns=FR).copy()
  if rule!='stored':flags=pd.DataFrame({dn:(qq.loc[dn,FR]<=alternatives.get(dn,np.nan)).values for dn in J.index},index=FR).T
  for mult in [0.,.5,1.]:
   aa=qq[FR].mask(flags,qq[FR]*mult);t=J.copy();t['AA']=np.log(aa[range(14,44)]+2).mean(1)-np.log(aa[range(1,13)]+2).mean(1);sens.append(dict(offset=2.,baseline='basal1-12',floor_rule=rule,flag_multiplier=mult,**fit(t,'AA',label='inferred flag substitution')))
 save(sens,'T03_offset_baseline_floor_sensitivities.tsv')

 clean=~ms[list(FR)].any(axis=1);rng=np.random.default_rng(SEED);dd=[]
 for _ in range(B):
  ix=rng.integers(len(J),size=len(J));t=J.iloc[ix];a=coef(t,'log_aa_increment');b=coef(t.iloc[np.where(clean.values[ix])[0]],'log_aa_increment');dd.append(b-a)
 dd=np.asarray(dd);good=dd[np.isfinite(dd)];full=coef(J,'log_aa_increment');sub=coef(J[clean],'log_aa_increment');save([dict(n_full=len(J),n_clean=int(clean.sum()),full_beta=full,clean_beta=sub,difference_clean_minus_full=sub-full,bootstrap_valid=len(good),ci_low=np.quantile(good,.025),ci_high=np.quantile(good,.975),interpretation='conditional sample comparison; excluding flagged donors can select on outcome and reduce precision')],'censor_full_vs_clean_paired_bootstrap.tsv')
 print('Censoring closure complete',round(time.time()-start,1),'seconds',flush=True)
if __name__=='__main__':main()
