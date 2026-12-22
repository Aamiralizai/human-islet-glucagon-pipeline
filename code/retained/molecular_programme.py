import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import json,sys
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from observed_physiology import fit,save,figsave,COV,PER10,SEED,B,OUT
GENES=['ARX','ISL1','NEUROD1','NKX2-2']
def z(s):return (s-s.mean())/s.std(ddof=1)
F=pd.read_csv(OUT/'donor_features_and_manifest.tsv',sep='\t').set_index('donor');F=F[F.primary_eligible].copy()
Q=pd.read_csv(OUT/'alpha_state_donor_qc.tsv',sep='\t');G=pd.read_csv(OUT/'alpha_state_gene_summaries.tsv',sep='\t')
allrows=[];features={};calibration=[]
for selection in ['annotated_alpha','qc_filtered']:
    q=Q[Q.selection==selection].set_index('donor').drop(columns='selection')
    g=G[G.selection==selection];a=g.pivot(index='donor',columns='gene',values='mean_log_expr');c=g.pivot(index='donor',columns='gene',values='count_sum')
    j=F.join(q,how='inner').join(a.add_prefix('expr_'));j=j.dropna(subset=['expr_'+x for x in GENES])

    scores=[]
    for gene in GENES:
        s=j['expr_'+gene];calibration.append({'selection':selection,'gene':gene,'donors':len(j),'donor_mean':s.mean(),'donor_sd':s.std()});scores.append(z(s))
    j['state_score']=z(pd.concat(scores,axis=1).mean(axis=1))
    logcpm=np.log2(c.loc[j.index,GENES].div(j.total_UMI,axis=0)*1e6+1)
    j['countsum_state_score']=z(logcpm.apply(z).mean(axis=1))
    j['high_state_logit']=np.log((j.n_high+.5)/(j.n_alpha-j.n_high+.5))
    j['ln_nalpha']=np.log(j.n_alpha);j['chemistry_v3']=(j.chemistry=='10Xv3').astype(float)
    j['ln_median_UMI']=np.log(j.median_nCount);j['ln_median_features']=np.log(j.median_nFeature)
    features[selection]=j
    for outcome in ['log_aa_increment','canonical_aa']:
        allrows.append(fit(j,outcome,COV+['state_score'],term='state_score',scale=1,label=selection+' primary clinical + HbA1c'))
        allrows.append(fit(j,outcome,[x for x in COV if x!='hba1c']+['state_score'],term='state_score',scale=1,label=selection+' demographics without HbA1c'))
        allrows.append(fit(j[j.n_alpha>=50],outcome,COV+['state_score'],term='state_score',scale=1,label=selection+' n_alpha >=50'))
        allrows.append(fit(j,outcome,COV+['state_score','median_percent_mt','ln_median_UMI'],term='state_score',scale=1,label=selection+' + RNA quality'))
        allrows.append(fit(j,outcome,COV+['state_score','median_percent_mt','ln_median_features'],term='state_score',scale=1,label=selection+' + RNA detected-feature count sensitivity'))
        cov=COV+['state_score']
        if j.chemistry_v3.nunique()>1:cov+=['chemistry_v3']
        allrows.append(fit(j,outcome,cov,term='state_score',scale=1,label=selection+' + chemistry'))
        allrows.append(fit(j,outcome,COV+['countsum_state_score'],term='countsum_state_score',scale=1,label=selection+' library-normalized count sums'))
        allrows.append(fit(j,outcome,COV+['high_state_logit'],term='high_state_logit',scale=1,label=selection+' high-state fraction sensitivity'))
        for group in ['control','T2D']:
            allrows.append(fit(j[j.group==group],outcome,COV+['state_score'],term='state_score',scale=1,label=selection+' '+group+' exploratory'))
        for omit in GENES:
            js=j.copy();others=['expr_'+x for x in GENES if x!=omit];js['leave1_state']=z(js[others].apply(z).mean(axis=1))
            allrows.append(fit(js,outcome,COV+['leave1_state'],term='leave1_state',scale=1,label=selection+' omit '+omit))
    allrows.append(fit(j,'state_score',label=selection+' state versus HbA1c'))

    save(j.reset_index(),f'molecular_donor_features_{selection}.tsv')
R=pd.DataFrame(allrows);R['fdr_primary_family']=np.nan
ix=R[(R.analysis=='annotated_alpha primary clinical + HbA1c')|((R.analysis=='annotated_alpha state versus HbA1c'))].index
R.loc[ix,'fdr_primary_family']=multipletests(R.loc[ix,'p'],method='fdr_bh')[1]
save(R,'external_state_associations.tsv');save(calibration,'external_state_donor_scaling.tsv')
J=features['annotated_alpha'];X=np.column_stack([np.ones(len(J)),J[COV+['state_score']].values]);rng=np.random.default_rng(SEED)
boot=[]
for outcome in ['log_aa_increment','canonical_aa']:
    yy=J[outcome].values;bs=[]
    for b in range(B):
        ix=rng.integers(len(J),size=len(J));xx=X[ix]
        if np.linalg.matrix_rank(xx)==xx.shape[1]:bs.append(np.linalg.lstsq(xx,yy[ix],rcond=None)[0][-1])
    boot.append({'outcome':outcome,'n':len(J),'valid_draws':len(bs),'ci_low':np.quantile(bs,.025),'ci_high':np.quantile(bs,.975),'bootstrap_median':np.median(bs)})
save(boot,'external_state_bootstrap.tsv')
diag=[]
for v in ['hba1c','log_aa_increment','median_percent_mt','median_nFeature','ln_median_UMI','n_alpha','expr_INS','expr_SST','expr_GCG']:
    rho,p=stats.spearmanr(J.state_score,J[v],nan_policy='omit');diag.append({'variable':v,'spearman_rho':rho,'p':p,'n':len(J)})
save(diag,'state_score_diagnostics.tsv')
coverage=[]
for available in [False,True]:
    j=F[F.positive_content_available==available]
    coverage.append({'content_available':available,'n':len(j),'n_T2D':int((j.group=='T2D').sum()),'hba1c_mean':j.hba1c.mean(),'hba1c_sd':j.hba1c.std(),'age_mean':j.age.mean(),'male_n':j.male.sum(),'bmi_mean':j.bmi.mean(),'isolation_year_mean':j.isolation_year.mean()})
save(coverage,'content_missingness_summary.tsv')
fig,axes=plt.subplots(1,2,figsize=(9,4))
for group,col in [('control','#2878A2'),('T2D','#C35A36')]:
    jj=J[J.group==group];axes[0].scatter(jj.state_score,jj.log_aa_increment,s=25,alpha=.8,color=col,label=group)
    axes[1].scatter(jj.state_score,jj.median_nCount,s=25,alpha=.8,color=col)
axes[0].set(xlabel='External four-gene state marker score (donor SD)',ylabel='AA minus basal: mean log(value + 2)');axes[0].legend(frameon=False)
axes[1].set(xlabel='External four-gene state marker score (donor SD)',ylabel='Median alpha-cell UMI count')
fig.tight_layout();figsave(fig,'figure3_external_state_and_quality')
meta={'external_reference':'Dai et al 2022 Cell Metab Figure 7; DOI 10.1016/j.cmet.2021.12.021','genes':GENES,'n_matched':len(J),'groups':J.group.value_counts().to_dict(),'minimum_alpha_cells':int(J.n_alpha.min()),'median_alpha_cells':float(J.n_alpha.median()),'maximum_alpha_cells':int(J.n_alpha.max()),'n_alpha_ge50':int((J.n_alpha>=50).sum()),'chemistry':J.chemistry.value_counts().to_dict(),'n_qc_filtered_matched':len(features['qc_filtered']),'score_definition':'equal mean of gene-wise z-scored donor mean log expression; composite standardized within matched primary sample; fixed genes, no outcome-selected weights','external_validation_status':'externally defined marker set; not an externally trained or independently validated classifier; full published-cohort overlap not established','primary_molecular_family':['observed AA contrast association','canonical AA contrast association','score versus HbA1c'],'bootstrap':B}
(OUT/'molecular_run_metadata.json').write_text(json.dumps(meta,indent=2))
print(json.dumps(meta,indent=2))
print(R[R.analysis.isin(['annotated_alpha primary clinical + HbA1c','annotated_alpha state versus HbA1c','annotated_alpha + RNA quality'])][['analysis','outcome','n','beta','ci_low','ci_high','p','fdr_primary_family']].to_string(index=False))
