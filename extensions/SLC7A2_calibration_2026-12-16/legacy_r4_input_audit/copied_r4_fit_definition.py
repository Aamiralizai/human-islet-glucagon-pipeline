import numpy as np
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
COV=['hba1c','age','male','bmi','isolation_year']

PER10=10/10.929

def bh(p):
 a=np.asarray(p,float);ok=np.isfinite(a);b=np.full(len(a),np.nan);b[ok]=multipletests(a[ok],method='fdr_bh')[1];return b

def fit(d,y,cov=COV,term='hba1c',scale=PER10,label=''):
 j=d.dropna(subset=[y]+cov);X=sm.add_constant(j[cov].astype(float),has_constant='add')
 if len(j)<len(cov)+4 or np.linalg.matrix_rank(X)<X.shape[1]:return dict(analysis=label,outcome=y,term=term,n=len(j),status='insufficient')
 f=sm.OLS(j[y].astype(float),X).fit(cov_type='HC3');lo,hi=f.conf_int().loc[term]
 return dict(analysis=label,outcome=y,term=term,n=len(j),beta=f.params[term]*scale,se=f.bse[term]*scale,ci_low=lo*scale,ci_high=hi*scale,p=f.pvalues[term],r2=f.rsquared,status='ok')
