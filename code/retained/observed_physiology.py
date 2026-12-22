import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']: os.environ[k]='1'
import sys,json,hashlib,re,platform,warnings
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from release_inputs import donor_role
import numpy as np,pandas as pd
import scipy,statsmodels,statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.dont_write_bytecode=True
import argparse
_ap=argparse.ArgumentParser(add_help=False);_ap.add_argument('--source-root',required=True);_ap.add_argument('--output-dir',required=True);_ap.add_argument('--evidence-dir',required=True);_args,_=_ap.parse_known_args()
ROOT=Path(_args.source_root); OUT=Path(_args.evidence_dir);OUT.mkdir(parents=True,exist_ok=True)
PER10=10/10.929; COV=['hba1c','age','male','bmi','isolation_year']; SEED=20261113; B=5000
WIN={'basal':(1,12),'AA':(14,43),'low':(45,63),'high':(65,83),'IBMX':(85,103),'wash':(105,123),'KCl':(125,140),'early':(14,18),'late':(31,43),'early_narrow':(14,16),'late_narrow':(38,43)}
def save(d,name,index=False):
    if not isinstance(d,pd.DataFrame): d=pd.DataFrame(d)
    d.to_csv(OUT/name,sep='\t',index=index)
def fit(data,y,cov=COV,term='hba1c',scale=PER10,label=''):
    j=data.dropna(subset=[y]+cov); X=sm.add_constant(j[cov].astype(float),has_constant='add'); yy=j[y].astype(float)
    if len(j)<=len(cov)+3 or np.linalg.matrix_rank(X)<X.shape[1]: return {'analysis':label,'outcome':y,'term':term,'n':len(j),'status':'insufficient_rank_or_n'}
    f=sm.OLS(yy,X).fit(cov_type='HC3'); lo,hi=f.conf_int().loc[term]
    return {'analysis':label,'outcome':y,'term':term,'n':len(j),'beta':f.params[term]*scale,'se':f.bse[term]*scale,'ci_low':lo*scale,'ci_high':hi*scale,'p':f.pvalues[term],'r2':f.rsquared,'outcome_sd':yy.std(),'effect_outcome_sd':f.params[term]*scale/yy.std(),'status':'ok'}
def boot(data,y,covs,term='hba1c',scale=PER10):
    j=data.dropna(subset=[y]+list(dict.fromkeys(c for cc in covs for c in cc))); rng=np.random.default_rng(SEED)
    arrays=[np.column_stack([np.ones(len(j)),j[c].astype(float).values]) for c in covs]; yy=j[y].values
    draws=np.full((B,len(covs)),np.nan)
    for b in range(B):
        ix=rng.integers(len(j),size=len(j))
        for k,(X,c) in enumerate(zip(arrays,covs)):
            if np.linalg.matrix_rank(X[ix])==X.shape[1]: draws[b,k]=np.linalg.lstsq(X[ix],yy[ix],rcond=None)[0][c.index(term)+1]*scale
    return j,draws
def figsave(fig,name):
    fig.savefig(OUT/(name+'.png'),dpi=180,bbox_inches='tight');fig.savefig(OUT/(name+'.svg'),bbox_inches='tight');plt.close(fig)
def main():
    D=pd.read_csv(ROOT/'data_derived/donors.tsv',sep='\t').set_index('donor');D['male']=(D.sex=='Male').astype(float)
    D['isolation_year']=D.isolation_year.fillna(D.isolation_year.median());D['T2D']=(D.group=='T2D').astype(float);D['hba1c_x_male']=(D.hba1c-D.hba1c.mean())*D.male
    E=pd.read_csv(ROOT/'data_derived/donor_effects_censored_Penn_glucagon.tsv',sep='\t').set_index('donor')
    L=pd.read_csv(ROOT/'code/data/processed/perifusion_long.tsv.gz',sep='\t'); L=L[(L.lab=='Penn')&(L.hormone=='glucagon')]
    vals=L.pivot(index='donor',columns='fraction',values='value').reindex(E.index)
    flags=L.pivot(index='donor',columns='fraction',values='censored').reindex_like(vals).fillna(False).astype(bool)
    F=D.join(pd.DataFrame(index=E.index),how='right')
    summary=L.groupby('donor').agg(content=('content','first'),content_nunique=('content','nunique'),dna_content=('dna_content','first'),time_step=('time_min',lambda x:float(np.nanmedian(np.diff(x)))),unit=('unit','first'),n_nonpositive=('value',lambda x:int((x<=0).sum())))
    F=F.join(summary); F['ln_content']=np.log(F.content.where(F.content>0))
    assert (F.content_nunique<=1).all();assert (F.time_step==1).all();assert vals.min().min()>-2
    F['canonical_aa']=E.gls_AA-E.gls_basal;F['canonical_kcl']=E.gls_KCl-E.gls_wash
    filled=vals.copy();missing=[]
    for w,(a,b) in WIN.items():
        if w in ['early','late','early_narrow','late_narrow']:continue
        cols=list(range(a,b+1)); v=vals[cols]; filled[cols]=v.interpolate(axis=1,limit_direction='both')
        for dn in v.index[v.isna().any(axis=1)]: missing.append({'donor':dn,'window':w,'missing_fractions':','.join(map(str,v.columns[v.loc[dn].isna()]))})
    save(missing,'interpolated_fractions.tsv')
    for w,(a,b) in WIN.items():
        v=filled[list(range(a,b+1))]
        F['raw_'+w]=v.mean(axis=1); F['log_'+w]=np.log(v+2).mean(axis=1)
    for scale in ['raw','log']:
        for out,s1,s0 in [('aa','AA','basal'),('early','early','basal'),('late','late','basal'),('kcl','KCl','wash'),('ibmx','IBMX','high'),('suppression','high','low'),('early_minus_late','early','late'),('early_minus_late_narrow','early_narrow','late_narrow')]:
            F[scale+'_'+out+'_increment']=F[scale+'_'+s1]-F[scale+'_'+s0]
        F[scale+'_aa_minus_kcl']=F[scale+'_aa_increment']-F[scale+'_kcl_increment']
    F['aa_increment_AUC_pg_per100islets']=30*F.raw_aa_increment

    for w in ['basal','AA','early','late','KCl','wash']:
        F['pct_'+w]=F['raw_'+w]/F.content.where(F.content>0)
    F['pct_aa_increment']=F.pct_AA-F.pct_basal;F['pct_early_minus_late']=F.pct_early-F.pct_late
    F['aa_fractional_increment_AUC_pct']=30*F.pct_aa_increment
    eligible=F.group.isin(['control','T2D'])&F[COV].notna().all(axis=1)&F.raw_aa_increment.notna()
    F['primary_eligible']=eligible;F['positive_content_available']=F.ln_content.notna()
    save(F.reset_index(),'donor_features_and_manifest.tsv')
    J=F[eligible].copy(); T=J[J.group=='T2D'].copy()
    print('Primary n',len(J),'T2D n',len(T),'content available',J.ln_content.notna().sum(),flush=True)
    rawfiles=list((ROOT/'code/data/raw/hpap/hpapdata').glob('*/Islet Studies/Islet physiology studies/Perifusions/*_Perifusion_data.csv'))
    headers=[]
    for f in rawfiles:
        d=pd.read_csv(f);dn=f.name.split('_')[0]; c=[c for c in d if c.strip().startswith('Glucagon Content')];r=[c for c in d if c.strip().startswith('Glucagon Release')]
        numeric_time=pd.to_numeric(d['Time (min)'],errors='coerce').notna();obs=d[numeric_time]
        content_unit=c[0] if c and 'pg/islet' in c[0] else (' '.join(d.loc[~numeric_time,c[0]].dropna().astype(str)) if c else '')
        release_unit=r[0] if r and 'pg/100' in r[0] else (' '.join(d.loc[~numeric_time,r[0]].dropna().astype(str)) if r else '')
        headers.append({'donor':dn,'content_header':c[0] if c else '', 'release_header':r[0] if r else '', 'content_unit_evidence':content_unit,'release_unit_evidence':release_unit,'content_first_row':pd.to_numeric(obs[c[0]],errors='coerce').iloc[0] if c else np.nan})
    H=pd.DataFrame(headers);H['parsed_content']=H.donor.map(summary.content);H['content_matches']=np.isclose(H.content_first_row,H.parsed_content,equal_nan=True)
    save(H,'content_source_units_audit.tsv')
    rows=[]
    for sample,j in [('full',J),('T2D',T)]:
        for outcome in ['canonical_aa','log_aa_increment','raw_aa_increment','aa_increment_AUC_pg_per100islets','pct_aa_increment','ln_content','raw_basal','raw_AA','raw_KCl','log_kcl_increment','log_ibmx_increment','log_aa_minus_kcl','raw_aa_minus_kcl']:
            rows.append(fit(j,outcome,label=sample+' clinical'))
        for outcome in ['canonical_aa','log_aa_increment','raw_aa_increment']:
            matched=j.dropna(subset=['ln_content',outcome]);rows.append(fit(matched,outcome,label=sample+' content-matched clinical'))
            rows.append(fit(matched,outcome,COV+['ln_content'],label=sample+' + content'))
        for tag,extra in [('quality',['viability','cold_ischemia_h']),('composition',['alpha_frac_hist'])]:
            for outcome in ['log_aa_increment','canonical_aa']:
                matched=j.dropna(subset=extra+['ln_content',outcome]);rows.append(fit(matched,outcome,label=sample+' '+tag+' matched clinical'))
                rows.append(fit(matched,outcome,COV+['ln_content']+extra,label=sample+' + content + '+tag))
    for outcome in ['canonical_aa','log_aa_increment','raw_aa_increment']:
        rows.append(fit(J,outcome,COV+['T2D'],label='full + diagnosis'))
        rows.append(fit(J,outcome,COV+['hba1c_x_male'],term='hba1c_x_male',label='formal HbA1c-by-sex interaction'))
        for sex in [0,1]: rows.append(fit(J[J.male==sex],outcome,[c for c in COV if c!='male'],label='female' if sex==0 else 'male'))
    save(rows,'content_and_severity_models.tsv')
    bootrows=[]
    for sample,j in [('full',J),('T2D',T)]:
        for outcome in ['canonical_aa','log_aa_increment','raw_aa_increment']:
            matched,draws=boot(j,outcome,[COV,COV+['ln_content']])
            for k,name in enumerate(['clinical','clinical + content','change_after_content']):
                a=draws[:,k] if k<2 else draws[:,1]-draws[:,0];a=a[np.isfinite(a)]
                bootrows.append({'sample':sample,'outcome':outcome,'model':name,'n':len(matched),'valid_draws':len(a),'boot_ci_low':np.quantile(a,.025),'boot_ci_high':np.quantile(a,.975),'boot_median':np.median(a)})
    save(bootrows,'paired_content_bootstrap.tsv')
    influence=[]
    for sample,j in [('full',J),('T2D',T)]:
        for outcome in ['canonical_aa','log_aa_increment']:
            for model,cov in [('clinical',COV),('content',COV+['ln_content'])]:
                jj=j.dropna(subset=[outcome]+cov);X=sm.add_constant(jj[cov]);h=sm.RLM(jj[outcome],X,M=sm.robust.norms.HuberT()).fit()
                loo=[]
                for dn in jj.index:
                    f=fit(jj.drop(index=dn),outcome,cov,label='loo');loo.append({'sample':sample,'outcome':outcome,'model':model,'excluded_donor':dn,'beta':f.get('beta',np.nan)})
                save(loo,f'influence_{sample}_{outcome}_{model}.tsv')
                influence.append({'sample':sample,'outcome':outcome,'model':model,'n':len(jj),'huber_beta':h.params.hba1c*PER10,'loo_min':min(x['beta'] for x in loo),'loo_max':max(x['beta'] for x in loo)})
    save(influence,'influence_summary.tsv')
    dupe=J.drop(index=[donor_role('duplicate_ineligible'),donor_role('duplicate_eligible')],errors='ignore')
    save([fit(dupe,o,COV,label='exclude deposited identical glucagon pair') for o in ['canonical_aa','log_aa_increment']],'duplicate_trace_sensitivity.tsv')

    kin=[]
    for sample,j in [('full',J),('T2D',T)]:
        for outcome in ['log_early_increment','log_late_increment','log_early_minus_late_increment','log_early_minus_late_narrow_increment','raw_early_minus_late_increment','pct_early_minus_late']:
            kin.append(fit(j,outcome,label=sample+' clinical'))
            kin.append(fit(j.dropna(subset=['ln_content']),outcome,COV+['ln_content'],label=sample+' + content'))
    for shift in [-1,0,1]:
        tmp=J.copy()
        tmp['shifted_phase_difference']=np.log(filled.loc[tmp.index,range(14+shift,19+shift)]+2).mean(axis=1)-np.log(filled.loc[tmp.index,range(31+shift,44+shift)]+2).mean(axis=1)
        kin.append(fit(tmp,'shifted_phase_difference',label=f'fixed phase boundary shift {shift:+d}'))
    floor_rows=[]
    for multiplier in [0.,.5,1.]:
        v=filled.loc[J.index].copy();mask=flags.loc[J.index,v.columns];v=v.mask(mask,v*multiplier)
        tmp=J.copy();tmp['floor_aa']=np.log(v[range(14,44)]+2).mean(axis=1)-np.log(v[range(1,13)]+2).mean(axis=1)
        tmp['floor_phase']=np.log(v[range(14,19)]+2).mean(axis=1)-np.log(v[range(31,44)]+2).mean(axis=1)
        for o in ['floor_aa','floor_phase']:
            floor_rows.append(fit(tmp,o,label=f'inferred-flag values multiplied by {multiplier}'))
            floor_rows.append(fit(tmp[tmp.group=='T2D'],o,label=f'T2D inferred-flag values multiplied by {multiplier}'))
    clean=J[~flags.loc[J.index,range(1,44)].any(axis=1)]
    for o in ['log_aa_increment','log_early_minus_late_increment']:
        floor_rows.append(fit(clean,o,label='no inferred floor flags in basal/AA'))
        floor_rows.append(fit(clean[clean.group=='T2D'],o,label='T2D no inferred floor flags in basal/AA'))
    save(floor_rows,'floor_observation_sensitivities.tsv');save(kin,'timing_models.tsv')

    jj=J.dropna(subset=COV).copy();X=np.column_stack([np.ones(len(jj)),jj[COV].values]);Y=np.log(filled.loc[jj.index,range(14,44)].values+2)-np.log(filled.loc[jj.index,range(1,13)].values+2).mean(axis=1)[:,None]
    pinv=np.linalg.pinv(X);coef=pinv@Y;res=Y-X@coef;leverage=np.sum(X*pinv.T,axis=1);se=np.sqrt(np.sum((pinv[1,:,None]*res/(1-leverage[:,None]))**2,axis=0))*PER10;beta=coef[1]*PER10
    rng=np.random.default_rng(SEED);draws=[];phaseboot=[];earlyboot=[];lateboot=[]
    for b in range(B):
        ix=rng.integers(len(jj),size=len(jj));xx=X[ix];yy=Y[ix]
        if np.linalg.matrix_rank(xx)<xx.shape[1]:continue
        bb=np.linalg.lstsq(xx,yy,rcond=None)[0][1]*PER10;draws.append(bb);earlyboot.append(bb[:5].mean());lateboot.append(bb[17:].mean());phaseboot.append(bb[:5].mean()-bb[17:].mean())
    draws=np.asarray(draws);crit=np.quantile(np.max(np.abs((draws-beta)/se),axis=1),.95)
    curve=pd.DataFrame({'fraction':range(14,44),'minutes_from_AA_solution_change':np.array(range(14,44))+19-30,'beta':beta,'hc3_se':se,'point_ci_low':beta-1.96*se,'point_ci_high':beta+1.96*se,'simultaneous_ci_low':beta-crit*se,'simultaneous_ci_high':beta+crit*se})
    save(curve,'fraction_HbA1c_effect_curve.tsv')
    save([{'endpoint':name,'n':len(jj),'valid_draws':len(draws),'boot_ci_low':np.quantile(a,.025),'boot_ci_high':np.quantile(a,.975),'boot_median':np.median(a)} for name,a in [('early',earlyboot),('late',lateboot),('early_minus_late',phaseboot)]],'timing_paired_bootstrap.tsv')

    fig,axes=plt.subplots(1,3,figsize=(13,3.8))
    for label,color in [('control','#2878A2'),('T2D','#C35A36')]:
        g=J[J.group==label]
        axes[0].scatter(g.hba1c,g.log_aa_increment,s=22,alpha=.75,label=label,color=color)
        axes[1].scatter(g.hba1c,g.content,s=22,alpha=.75,color=color)
    axes[0].set(xlabel='HbA1c (%)',ylabel='AA minus basal: mean log(value + 2)');axes[0].legend(frameon=False)
    axes[1].set(xlabel='HbA1c (%)',ylabel='Glucagon content (pg/islet)',yscale='log')
    rr=pd.DataFrame(rows);show=rr[(rr.outcome=='log_aa_increment')&rr.analysis.isin(['full content-matched clinical','full + content','T2D content-matched clinical','T2D + content'])]
    for k,(_,r) in enumerate(show.iterrows()):axes[2].errorbar(r.beta,k,xerr=[[r.beta-r.ci_low],[r.ci_high-r.beta]],fmt='o',color='#2C5868')
    labels=[str(r.analysis).replace('content-matched clinical','clinical')+' (n='+str(int(r.n))+')' for _,r in show.iterrows()]
    axes[2].set_yticks(range(len(show)),labels);axes[2].axvline(0,color='gray',lw=1);axes[2].set_xlabel('Effect per 10 mmol/mol HbA1c')
    fig.tight_layout();figsave(fig,'figure1_stores_and_severity')
    fig,ax=plt.subplots(figsize=(7.5,4));tt=curve.minutes_from_AA_solution_change.to_numpy();ax.fill_between(tt,curve.simultaneous_ci_low,curve.simultaneous_ci_high,color='#87B0BE',alpha=.35,label='95% donor-bootstrap simultaneous band');ax.plot(tt,beta,color='#235A70');ax.axhline(0,color='gray',lw=1);ax.set(xlabel='Minutes after recorded AA solution change',ylabel='HbA1c effect on log increment\nper 10 mmol/mol');ax.legend(frameon=False,fontsize=8);fig.tight_layout();figsave(fig,'figure2_temporal_effect')
    env={'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'statsmodels':statsmodels.__version__,'bootstrap_draws':B,'seed':SEED,'n_primary':len(J),'n_T2D':len(T),'curve_band_critical_value':float(crit),'band_method':'max absolute centred bootstrap coefficient / original HC3 SE; 95th percentile across AA fractions','floor_flagged_primary_donors':int(flags.loc[J.index,range(1,44)].any(axis=1).sum()),'content_source_mismatch_count':int((~H.content_matches).sum())}
    (OUT/'physiology_run_metadata.json').write_text(json.dumps(env,indent=2))
    print(pd.DataFrame(rows).query("outcome=='log_aa_increment' and analysis in ['full clinical','full + content','T2D clinical','T2D + content']")[['analysis','n','beta','ci_low','ci_high','p']].to_string(index=False),flush=True)
    print(pd.DataFrame(kin).query("outcome=='log_early_minus_late_increment'")[['analysis','n','beta','ci_low','ci_high','p']].to_string(index=False),flush=True)
    print('Physiology analyses complete',flush=True)
if __name__=='__main__':main()
