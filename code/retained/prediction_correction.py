from context import *
import time
MODELS={'Clinical baseline':None,'Clinical plus observed AA log contrast':'log_aa_increment','Clinical plus native AA increment':'raw_aa_increment','Clinical plus observed glucose contrast':'log_suppression_increment','Clinical plus conventional inhibition index':'conventional_II','Clinical plus conventional low-glucose AUC':'conventional_low_AUC'}
def predict_cv(d,weights,repeats,seed):
 n=len(d);y=d.hba1c.values;predictors=['age','male','bmi','isolation_year_raw'];rng=np.random.default_rng(seed);errors=np.zeros((len(MODELS),repeats));preds=[]
 for rep in range(repeats):
  perm=rng.permutation(n);fold=np.empty(n,int);fold[perm]=np.arange(n)%5;pp=np.full((n,len(MODELS)),np.nan)
  for k in range(5):
   tr=(fold!=k)&(weights>0);te=fold==k;w=weights[tr]
   for col,(label,feature) in enumerate(MODELS.items()):
    names=predictors+([feature] if feature else []);xx=d[names].to_numpy(float).copy()
    for c in range(xx.shape[1]):
     missing=~np.isfinite(xx[:,c]);vals=np.repeat(xx[tr,c],weights[tr].astype(int));val=float(np.nanmedian(vals));xx[missing,c]=val
    mean=np.average(xx[tr],axis=0,weights=w);sd=np.sqrt(np.average((xx[tr]-mean)**2,axis=0,weights=w));sd=np.where(sd>1e-12,sd,1.);xx=(xx-mean)/sd;X=np.column_stack([np.ones(n),xx]);coef=np.linalg.lstsq(X[tr]*np.sqrt(w[:,None]),y[tr]*np.sqrt(w),rcond=None)[0];pp[te,col]=X[te]@coef
  errors[:,rep]=np.average((pp-y[:,None])**2,axis=0,weights=weights)
  if np.all(weights==1):
   for i,dn in enumerate(d.index):preds.append(dict(repeat=rep,donor=dn,observed_HbA1c=y[i],**{label:pp[i,j] for j,label in enumerate(MODELS)}))
 return errors.mean(1),preds
def main():
 start=time.time();_,d=frozen();D=read(R/'data_derived/donors.tsv').set_index('donor');P=read(R/'data_derived/donor_phenotypes.tsv').set_index('donor');d['isolation_year_raw']=D.isolation_year;d['conventional_II']=-P['Penn | glucagon | conventional G16.7 II'];d['conventional_low_AUC']=P['Penn | glucagon | conventional AA+G3 AUC'];features=[f for f in MODELS.values() if f];d=d.dropna(subset=['hba1c','age','male','bmi']+features)
 n=len(d);mse,pred=predict_cv(d,np.ones(n,int),20,SEED);save(pred,'prediction_out_of_fold_donor_values.tsv');variance=np.var(d.hba1c.values);rng=np.random.default_rng(SEED);draw=[]
 for b in range(500):
  weights=np.bincount(rng.integers(n,size=n),minlength=n);e,_=predict_cv(d,weights,5,SEED+b+100);vy=np.average((d.hba1c-np.average(d.hba1c,weights=weights))**2,weights=weights)
  for k,label in enumerate(MODELS):draw.append(dict(bootstrap=b,model=label,MSE=e[k],delta_MSE=e[k]-e[0],R2=1-e[k]/vy,delta_R2=(e[0]-e[k])/vy))
  if (b+1)%100==0:print('CV donor bootstrap',b+1,'elapsed',round(time.time()-start,1),flush=True)
 dr=pd.DataFrame(draw);save(dr,'prediction_paired_full_refit_bootstrap.tsv');rows=[]
 for k,label in enumerate(MODELS):
  q=dr[dr.model==label];rows.append(dict(model=label,n=n,repeats=20,folds=5,MSE=mse[k],RMSE=np.sqrt(mse[k]),R2=1-mse[k]/variance,delta_MSE=mse[k]-mse[0],delta_MSE_ci_low=q.delta_MSE.quantile(.025),delta_MSE_ci_high=q.delta_MSE.quantile(.975),delta_R2=(mse[0]-mse[k])/variance,delta_R2_ci_low=q.delta_R2.quantile(.025),delta_R2_ci_high=q.delta_R2.quantile(.975),bootstrap_refits=500,bootstrap_CV_repeats=5))
 save(rows,'T11_corrected_prediction.tsv');save(d.reset_index(),'prediction_donor_whitelist.tsv');jsonsave(dict(outcome='HbA1c percent',clinical_features=['age','sex','BMI','isolation year'],excluded_predictor='HbA1c never enters the predictors',folding='shared fivefold donor assignments across all models; donor replicates remain in one fold in each bootstrap',preprocessing='training-only weighted-median imputation, centering and scaling',phenotype_features='raw within-donor summaries or conventional within-donor traits; no full-cohort fitted hierarchical features used for prediction',uncertainty='500 whole-donor resamples refit preprocessing and all regression models; 5 repeated CV splits per resample; shared resample/folds across models; percentile intervals include model refitting',validation_scope='internal exploratory CV, no clinical diagnostic validation, no feature selection or tuning',n=n,seconds=time.time()-start),'prediction_validation_metadata.json');print(pd.DataFrame(rows).to_string(index=False))
if __name__=='__main__':main()
