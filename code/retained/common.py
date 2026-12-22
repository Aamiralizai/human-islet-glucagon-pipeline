import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import argparse
_ap=argparse.ArgumentParser(add_help=False);_ap.add_argument('--source-root',required=True);_ap.add_argument('--output-dir',required=True);_ap.add_argument('--evidence-dir',required=True);_args,_=_ap.parse_known_args()
O=Path(_args.evidence_dir);R=Path(_args.source_root);P=O
COV=['hba1c','age','male','bmi','isolation_year'];PER10=10/10.929;B=2000;SEED=20261113
def save(d,name,index=False):
 if not isinstance(d,pd.DataFrame):d=pd.DataFrame(d)
 d.to_csv(O/name,sep='\t',index=index)
def model(d,y,cov=COV,term='hba1c',scale=PER10,label=''):
 j=d.dropna(subset=[y]+cov);X=sm.add_constant(j[cov].astype(float),has_constant='add')
 if len(j)<=len(cov)+3 or np.linalg.matrix_rank(X)<X.shape[1]:return dict(analysis=label,outcome=y,term=term,n=len(j),status='insufficient')
 f=sm.OLS(j[y].astype(float),X).fit(cov_type='HC3');a,b=f.conf_int().loc[term]
 return dict(analysis=label,outcome=y,term=term,n=len(j),beta=f.params[term]*scale,se=f.bse[term]*scale,ci_low=a*scale,ci_high=b*scale,p=f.pvalues[term],r2=f.rsquared,status='ok')
def olscoef(d,y,cov,term='hba1c',scale=PER10):
 X=np.column_stack([np.ones(len(d)),d[cov].values.astype(float)])
 if np.linalg.matrix_rank(X)<X.shape[1]:return np.nan
 return np.linalg.lstsq(X,d[y].values,rcond=None)[0][cov.index(term)+1]*scale
def bootstrap(d,y,cov,term='hba1c',scale=PER10):
 j=d.dropna(subset=[y]+cov);rng=np.random.default_rng(SEED);a=np.array([olscoef(j.iloc[rng.integers(len(j),size=len(j))],y,cov,term,scale) for _ in range(B)]);a=a[np.isfinite(a)]
 return dict(n=len(j),valid_draws=len(a),boot_ci_low=np.quantile(a,.025),boot_ci_high=np.quantile(a,.975),boot_median=np.median(a))
def pc(d,cols):
 a=d[cols].values.astype(float);z=(a-a.mean(0))/a.std(0,ddof=1);u,s,v=np.linalg.svd(z,full_matrices=False);w=v[0]
 if w.sum()<0:w=-w
 return z@w,w,s[0]**2/np.sum(s**2)
def figsave(fig,name):
 fig.savefig(O/(name+'.png'),dpi=175,bbox_inches='tight');fig.savefig(O/(name+'.svg'),bbox_inches='tight');plt.close(fig)
