"""Regenerate the construction null using the archived reference loadings.

The unavailable historical PanKbase donor trait matrix is NOT silently invented.
The reference loading matrix is a declared frozen input; simulated traits,
factor solutions and model recovery are regenerated here.
"""
from context import *
from glucv2 import data
from glucv2.model import WindowModel,decompose
from glucv2.traits import vanderbilt_traits,inverse_normal,parallel_analysis,axes,congruence

def main():
 data.ROOT=R/'code'
 D=data.load_matrix('Vanderbilt','glucagon')
 m=WindowModel(D['R'],D['frac'],D['win']);fits={k:m.fit(k) for k in ['capacity','capacity_diag','full']}
 a=data.contrast_vector('Vanderbilt','Glucose suppression (5.6 to 16.7 mM)')
 L=read(I/'archived_null_pankbase_axes.tsv').iloc[:,1:].to_numpy(float)
 positive=dict(fits['capacity']);positive['Sigma']=positive['Sigma'].copy();ix=D['windows'].index('G16.7');positive['Sigma'][ix,ix]+=.04
 scenarios={'A capacity only':fits['capacity'],'B capacity + independent window effects':fits['capacity_diag'],'C fitted full model':fits['full'],'D positive control (glucose suppression SD 0.20)':positive}
 rng=np.random.default_rng(11);mm=WindowModel(np.zeros((400,m.T)),D['frac'],D['win']);rows=[]
 for name,f in scenarios.items():
  for rep in range(20):
   residual,_=mm.simulate(f,N=400,rng=rng.integers(1<<31));linear=np.maximum(np.exp(D['mu']+residual)-D['offset'],1e-6)
   t=vanderbilt_traits(linear).replace([np.inf,-np.inf],np.nan);t=t.fillna(t.median())
   z=np.column_stack([inverse_normal(t[c]) for c in t]);k,ev=parallel_analysis(z,n_iter=100,seed=rep);co=congruence(L,axes(t,max(k,1))) if k else [np.nan]*L.shape[1]
   y=np.log(linear+D['offset']);model=WindowModel(y-y.mean(0),D['frac'],D['win']);ff={kind:model.fit(kind) for kind in ['capacity','capacity_diag','full']}
   rows.append(dict(scenario=name,rep=rep,N=400,conv_axes_retained=k,conv_first_eigenvalue=ev[0],**{f'congruence_pankbase_axis{j+1}':v for j,v in enumerate(co)},model_specific_share=decompose(ff['full']['Sigma'])['specific_share'],true_specific_share=decompose(f['Sigma'])['specific_share'],LR_diag_vs_capacity=2*(ff['capacity_diag']['loglik']-ff['capacity']['loglik']),LR_full_vs_diag=2*(ff['full']['loglik']-ff['capacity_diag']['loglik']),glucose_suppression_SD_est=np.sqrt(max(a@ff['full']['Sigma']@a,0)),glucose_suppression_SD_true=np.sqrt(max(a@f['Sigma']@a,0)),optimizers_success=all(x['converged'] for x in ff.values())))
  print('Construction null completed',name,flush=True)
 d=pd.DataFrame(rows);save(d,'construction_null_draws.tsv')
 s=d.groupby('scenario').agg(reps=('rep','size'),congruence_axis1=('congruence_pankbase_axis1','median'),congruence_axis2=('congruence_pankbase_axis2','median'),axes_min=('conv_axes_retained','min'),axes_max=('conv_axes_retained','max'),recovered_SD=('glucose_suppression_SD_est','median'),true_SD=('glucose_suppression_SD_true','first'),optimizer_failures=('optimizers_success',lambda x:int((~x).sum()))).reset_index();save(s,'construction_null_summary.tsv')
 jsonsave(dict(seed=11,replicates_per_scenario=20,donors_per_replicate=400,reference='Frozen archived PanKbase loadings; original reference donor matrix unavailable',fitted_source_donors=len(D['donors']),offset=D['offset'],model_fits={k:bool(f['converged']) for k,f in fits.items()}),'construction_null_metadata.json')
 print(s.to_string(index=False),flush=True)
if __name__=='__main__':main()
