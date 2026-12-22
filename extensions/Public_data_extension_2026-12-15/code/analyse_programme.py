"""Execute only the locally frozen exploratory programme tests."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json
import numpy as np
import pandas as pd
import scipy.stats as st
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

BASE=Path(__file__).resolve().parents[1]
OUT=BASE/'results';SEED=20261215
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
gate=json.loads((BASE/'qa/programme_measurability_gate.json').read_text(encoding='utf-8'))
assert gate['gate_passed'],'Frozen measurability failed; no outcome test permitted'
assert sha(BASE/'plans/Analysis_plan.txt')==gate['plan_sha256']
F=pd.read_csv(OUT/'programme_donor_features.tsv',sep='\t').set_index('donor')
eligible=F.primary_molecular_eligible.astype(str).str.lower().eq('true')
P=F.loc[eligible].copy()
CLIN=['hba1c','age','male','bmi','isolation_year']
TECH=['ln_median_features','chemistry_v3'];COV=CLIN+TECH
records=[]

def model(data,outcome,covariates,label,term='programme_z',kind='OLS_HC3_t'):
    cols=list(dict.fromkeys([term]+covariates))
    d=data.dropna(subset=[outcome]+cols).copy();X=d[cols].astype(float).copy()
    for col in cols:
        if col!=term and X[col].std(ddof=1)>0:
            X[col]=(X[col]-X[col].mean())/X[col].std(ddof=1)
    X=sm.add_constant(X,has_constant='add')
    rank=int(np.linalg.matrix_rank(X));condition=float(np.linalg.cond(X))
    row=dict(analysis=label,outcome=outcome,term=term,method=kind,n=len(d),
             n_parameters=X.shape[1],rank=rank,condition_number=condition,
             covariates=';'.join(covariates),status='ok')
    if rank<X.shape[1] or len(d)<=X.shape[1]+2:
        row['status']='insufficient_rank_or_residual_df';return row,None,d,X
    if kind=='OLS_HC3_t':f=sm.OLS(d[outcome],X).fit(cov_type='HC3',use_t=True)
    elif kind=='Huber_H1':f=sm.RLM(d[outcome],X,M=sm.robust.norms.HuberT()).fit(cov='H1')
    else:raise ValueError(kind)
    lo,hi=f.conf_int().loc[term]
    row.update(beta=float(f.params[term]),se=float(f.bse[term]),ci_low=float(lo),
       ci_high=float(hi),p=float(f.pvalues[term]),residual_df=float(f.df_resid),
       outcome_sd=float(d[outcome].std(ddof=1)),
       beta_outcome_sd=float(f.params[term]/d[outcome].std(ddof=1)))
    if hasattr(f,'rsquared'):row['r_squared']=float(f.rsquared)
    return row,f,d,X

def add(*args,**kwargs):
    row,f,d,X=model(*args,**kwargs);records.append(row);return row,f,d,X

def run():
    primary,fit,D,X=add(P,'log_aa_increment',COV,'PRIMARY: clinical + detection + chemistry')
    assert primary['status']=='ok'
    secondary=[]
    r,*_=add(P,'log_aa_minus_kcl',COV,'SECONDARY: direct AA-minus-KCl');secondary.append(r)
    r,*_=add(P,'hba1c',[c for c in COV if c!='hba1c'],'SECONDARY: programme and HbA1c');secondary.append(r)
    sec_p=[r.get('p',np.nan) for r in secondary]
    if np.isfinite(sec_p).all():
        for r,q in zip(secondary,multipletests(sec_p,method='fdr_bh')[1]):
            r['q_BH_secondary_family']=float(q)
    if np.isfinite([primary['p']]+sec_p).all():
        for r,q in zip([primary]+secondary,multipletests([primary['p']]+sec_p,method='fdr_bh')[1]):
            r['q_BH_three_tests_sensitivity']=float(q)
    add(P,'log_aa_increment',CLIN,'SENSITIVITY: clinical only')
    add(P,'log_aa_increment',COV+['ln_median_UMI','median_percent_MT'],
        'SENSITIVITY: additional RNA count and mitochondrial QC')
    add(F,'log_aa_increment',COV,'SENSITIVITY: all linked donors including low cell count')
    add(P,'raw_aa_increment',COV,'SENSITIVITY: native secretion increment')
    add(P,'log_aa_increment',COV,'SENSITIVITY: mean-log expression programme',term='mean_log_programme_z')
    add(P,'log_aa_increment',COV,'SENSITIVITY: Huber regression',kind='Huber_H1')
    finish(primary,secondary,D,X)

def finish(primary,secondary,D,X):
    loo=[]
    for donor in P.index:
        row,*_=model(P.drop(index=donor),'log_aa_increment',COV,'leave_one_donor_out')
        row['excluded_donor']=donor;loo.append(row)
    pd.DataFrame(loo).to_csv(OUT/'leave_one_donor_out.tsv',sep='\t',index=False)
    rng=np.random.default_rng(SEED);xx=X.to_numpy(float);yy=D.log_aa_increment.to_numpy(float)
    term_index=list(X.columns).index('programme_z');draws=[];failed=0
    for draw in range(5000):
        ix=rng.integers(len(D),size=len(D));z=xx[ix]
        if np.linalg.matrix_rank(z)!=z.shape[1]:failed+=1;continue
        draws.append(dict(draw=draw,beta=float(np.linalg.lstsq(z,yy[ix],rcond=None)[0][term_index])))
    B=pd.DataFrame(draws);B.to_csv(OUT/'donor_bootstrap_draws.tsv',sep='\t',index=False)
    bootstrap=dict(requested_draws=5000,valid_draws=len(B),rank_failed_draws=failed,seed=SEED,
       median=float(B.beta.median()),ci_low=float(B.beta.quantile(.025)),ci_high=float(B.beta.quantile(.975)),
       score_and_gene_selection_refitted=False,
       interpretation='Whole-donor resampling conditional on the fixed signature and score calibration')
    diag=[]
    for var in ['hba1c','n_alpha_cells','median_nCount_RNA','median_nFeature_RNA',
                'median_percent_MT','chemistry_v3']:
        a,b=st.spearmanr(P.programme_z,P[var],nan_policy='omit')
        diag.append(dict(variable=var,n=len(P),spearman_rho=float(a),p=float(b)))
    old=BASE.parent/'Submission_revision_r4_2026-11-24/release/retained_analyses/evidence/molecular_donor_features_annotated_alpha.tsv'
    prior=pd.read_csv(old,sep='\t').set_index('donor')
    merged=P.join(prior[['state_score']],how='inner')
    a,b=st.spearmanr(merged.programme_z,merged.state_score)
    diag.append(dict(variable='previous_four_gene_state_score',n=len(merged),spearman_rho=float(a),p=float(b)))
    pd.DataFrame(diag).to_csv(OUT/'programme_quality_diagnostics.tsv',sep='\t',index=False)
    nuisance=X.drop(columns='programme_z').to_numpy(float)
    rx=P.programme_z.to_numpy()-nuisance@np.linalg.lstsq(nuisance,P.programme_z,rcond=None)[0]
    ry=yy-nuisance@np.linalg.lstsq(nuisance,yy,rcond=None)[0]
    pd.DataFrame(dict(donor=P.index,group=P.group,exposure_residual=rx,outcome_residual=ry)).to_csv(
        OUT/'primary_partial_residuals.tsv',sep='\t',index=False)
    vif=float(np.sum((P.programme_z-P.programme_z.mean())**2)/np.sum(rx**2))
    base_resid_sd=float(np.sqrt(np.sum(ry**2)/(len(P)-nuisance.shape[1])))
    approx_se=float(base_resid_sd/np.sqrt(np.sum(rx**2)))
    df=float(primary['residual_df']);critical=float(st.t.ppf(.975,df))
    precision=dict(n=len(P),residual_df=df,nuisance_parameters=nuisance.shape[1],
       exposure_variance_inflation=vif,exposure_residual_sum_squares=float(rx@rx),
       baseline_outcome_residual_SD=base_resid_sd,approximate_OLS_SE=approx_se,
       approximate_OLS_95CI_halfwidth=critical*approx_se,
       approximate_80pct_detectable_absolute_coefficient=float((critical+st.norm.ppf(.80))*approx_se),
       limitation='Gaussian homoscedastic design approximation, not HC3 power or evidence of biological absence')
    ordinary=sm.OLS(yy,xx).fit();influence=ordinary.get_influence()
    pd.DataFrame(dict(donor=P.index,leverage=influence.hat_matrix_diag,cooks_distance=influence.cooks_distance[0],
        studentized_residual=influence.resid_studentized_external)).to_csv(OUT/'primary_influence.tsv',sep='\t',index=False)
    pd.DataFrame(records).to_csv(OUT/'programme_models.tsv',sep='\t',index=False)
    summary=dict(date='2026-12-15',completed_utc=datetime.now(timezone.utc).isoformat(),
       plan_sha256=gate['plan_sha256'],primary=primary,secondary=secondary,bootstrap=bootstrap,
       precision=precision,leave_one_out_beta_min=float(pd.DataFrame(loo).beta.min()),
       leave_one_out_beta_max=float(pd.DataFrame(loo).beta.max()),
       primary_group_counts=P.group.value_counts().to_dict(),
       pending_sensitivities=['Prior QC-filtered cell predicate unavailable','100 fixed-size cell subsamples'],
       interpretation_scope='Exploratory within-HPAP mouse knockdown-like programme association; no causal mechanism or independent AA replication')
    (OUT/'programme_analysis_summary.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':run()

