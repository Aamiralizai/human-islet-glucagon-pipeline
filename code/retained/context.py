import os,sys,argparse,json,hashlib
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
sys.dont_write_bytecode=True
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests
BASE=Path(__file__).resolve().parents[1]
ap=argparse.ArgumentParser(add_help=False);ap.add_argument('--source-root',required=True);ap.add_argument('--output-dir',default=str(BASE));ap.add_argument('--evidence-dir',default=str(BASE/'evidence_inputs'));ARGS,_=ap.parse_known_args()
R=Path(ARGS.source_root);O=Path(ARGS.output_dir).resolve();I=Path(ARGS.evidence_dir).resolve();COV=['hba1c','age','male','bmi','isolation_year'];PER10=10/10.929;SEED=20261113;B=2000
assert R.resolve()!=O and R.resolve() not in O.parents,'Never write inside the canonical source'
for d in ['tables','figures','logs']:(O/d).mkdir(parents=True,exist_ok=True)
def read(p):return pd.read_csv(p,sep='\t')
def save(d,name,index=False):
 if not isinstance(d,pd.DataFrame):d=pd.DataFrame(d)
 d.to_csv(O/'tables'/name,sep='\t',index=index)
def bh(p):
 a=np.asarray(p,float);ok=np.isfinite(a);b=np.full(len(a),np.nan);b[ok]=multipletests(a[ok],method='fdr_bh')[1];return b
def fit(d,y,cov=COV,term='hba1c',scale=PER10,label=''):
 j=d.dropna(subset=[y]+cov);X=sm.add_constant(j[cov].astype(float),has_constant='add')
 if len(j)<len(cov)+4 or np.linalg.matrix_rank(X)<X.shape[1]:return dict(analysis=label,outcome=y,term=term,n=len(j),status='insufficient')
 f=sm.OLS(j[y].astype(float),X).fit(cov_type='HC3');lo,hi=f.conf_int().loc[term]
 return dict(analysis=label,outcome=y,term=term,n=len(j),beta=f.params[term]*scale,se=f.bse[term]*scale,ci_low=lo*scale,ci_high=hi*scale,p=f.pvalues[term],r2=f.rsquared,status='ok')
def coef(d,y,cov=COV,term='hba1c',scale=PER10):
 X=np.column_stack([np.ones(len(d)),d[cov].values.astype(float)])
 if np.linalg.matrix_rank(X)<X.shape[1]:return np.nan
 return np.linalg.lstsq(X,d[y].values,rcond=None)[0][cov.index(term)+1]*scale
def frozen():
 F=read(I/'donor_features_and_manifest.tsv').set_index('donor');return F,F[F.primary_eligible].copy()
def source_donors():
 D=read(R/'data_derived/donors.tsv').set_index('donor');D['male']=D.sex.map({'Male':1.,'Female':0.});D['year_was_imputed']=D.isolation_year.isna();D['isolation_year']=D.isolation_year.fillna(D.isolation_year.median());return D
def jsonsave(d,name):(O/name).write_text(json.dumps(d,indent=2,default=str),encoding='utf-8')
