"""Positive-concentration lognormal sensitivity following the shifted-log support diagnostic."""
from context import *
from censoring_corrections import DiagnosticFit,FR,PH,CON
from glucv2.censored import rubin
def main():
 F,J=frozen();L=read(R/'code/data/processed/perifusion_long.tsv.gz');ids=read(R/'data_derived/donor_effects_censored_Penn_glucagon.tsv').donor;g=L[(L.lab=='Penn')&(L.hormone=='glucagon')];v=g.pivot(index='donor',columns='fraction',values='value').loc[ids];m=g.pivot(index='donor',columns='fraction',values='censored').loc[ids].infer_objects(copy=False).fillna(False).astype(bool)
 for cols in [range(1,13),range(14,44)]:v[list(cols)]=v[list(cols)].interpolate(axis=1,limit_direction='both')
 assert (v[FR]>0).all().all();Y=np.log(v[FR].values);cf=DiagnosticFit(Y,m[FR].values,Y,FR,PH,seed=20261113);cf.working_offset=0.;trace,diag=cf.fit_diagnostic(40);imps=cf.imputations(50);ix=v.index.get_indexer(J.index);rows=[]
 for b,imp in enumerate(imps):
  yy=imp['gls']@CON.T
  for sample,mask in [('all',np.ones(len(J),bool)),('T2D',J.group.eq('T2D').values)]:
   t=J.loc[mask].copy()
   for k,name in enumerate(['AA_weighted','early_minus_late']):t['target']=yy[ix[mask],k];r=fit(t,'target');rows.append(dict(sample=sample,target=name,imputation=b,beta=r['beta'],variance=r['se']**2))
 d=pd.DataFrame(rows);save(d,'censor_positive_log_MI_draws.tsv');summary=[]
 for (sample,target),q in d.groupby(['sample','target']):
  r=rubin(q.beta,q.variance);crit=stats.t.ppf(.975,r['df']);summary.append(dict(sample=sample,target=target,transform='log(value), offset0',n=43 if sample=='T2D' else 112,beta=r['estimate'],se=r['se'],ci_low=r['estimate']-crit*r['se'],ci_high=r['estimate']+crit*r['se'],p=r['p'],FMI=r['fmi'],imputations=50))
 save(summary,'T04_positive_log_sensitivity.tsv');jsonsave(dict(**diag,seed=20261113,iterations=40,physical_support='An unshifted lognormal working model implies strictly positive concentration; included after detecting below-zero back-transforms in some shifted-log imputations. This is a different measurement-scale assumption, not a preferred estimate selected by p value.'),'positive_log_fit_diagnostics.json');print(pd.DataFrame(summary).to_string(index=False))
if __name__=='__main__':main()
