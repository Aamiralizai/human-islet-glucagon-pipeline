"""Independent normal-equation/HC3/t verification using fabricated donors only."""
import sys
sys.dont_write_bytecode=True
import json
from datetime import datetime,timezone
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
import conditional_aa as aa


def manual_hc3(y,x,c):
    """Direct linear algebra, independent of statsmodels fitting/test APIs."""
    bread=np.linalg.inv(x.T@x)
    beta=bread@x.T@y
    residual=y-x@beta
    h=np.diag(x@bread@x.T)
    adjusted=(residual/(1-h))**2
    meat=np.zeros_like(bread)
    for i in range(len(y)):meat+=adjusted[i]*np.outer(x[i],x[i])
    covariance=bread@meat@bread
    estimate=float(c@beta);se=float(np.sqrt(c@covariance@c))
    df=len(y)-x.shape[1];q=student_t.ppf(.975,df)
    return {'beta':estimate,'se_HC3':se,'ci_low':estimate-q*se,'ci_high':estimate+q*se,
            'p':float(2*student_t.sf(abs(estimate/se),df)),'df_resid':df}


def fake_frame(n=38):
    rng=np.random.default_rng(7001)
    a=rng.normal(.10,.025,n);b=rng.normal(.07,.02,n)
    s=1-a-b
    d=pd.DataFrame({'donor':['SYNTH_%03d'%i for i in range(n)],'S':s,'E_alpha':a,'E_beta':b,
                    'age':rng.uniform(22,65,n),'T2D':(np.arange(n)%5==0).astype(int),
                    'assay':np.where(np.arange(n)%3==0,'EM-Seq','WGBS'),
                    'alpha_mixture_fraction':rng.uniform(.72,.96,n),
                    'beta_mixture_fraction':rng.uniform(.79,.98,n),
                    'hba1c':rng.uniform(4.8,7.3,n),'bmi':rng.uniform(20,35,n),
                    'male':rng.integers(0,2,n),'isolation_year':rng.integers(2015,2026,n),
                    'alpha_frac_hist':rng.uniform(.15,.5,n)})
    d=aa.scaled(d)
    d[aa.Y]=.65*d.S_point1-1.2*d.age10+.5*d.T2D-.3*d.EMSeq+.4*d.alpha_mixture_fraction-.2*d.beta_mixture_fraction+rng.normal(0,.2,n)
    d['log_aa_increment']=d[aa.Y]+rng.normal(.7,.05,n)
    d['log_kcl_increment']=d.log_aa_increment-d[aa.Y]
    d['raw_aa_minus_kcl']=40*d[aa.Y]+rng.normal(0,2,n)
    return d


def main():
    d=fake_frame();gate={'analysis_branch':'validated_proxy','protocol_scope':'pooled_validated'}
    cov=aa.covariates(gate);pred=['S_point1']+cov
    got,_=aa.fit(d,aa.Y,pred)
    x=np.column_stack([np.ones(len(d)),d[pred].to_numpy()]);y=d[aa.Y].to_numpy()
    c=np.zeros(x.shape[1]);c[1]=1
    direct=manual_hc3(y,x,c)
    differences={k:abs(got[k]-direct[k]) for k in direct}
    assert all(v<1e-9 for v in differences.values()),differences
    assert got['beta']>0 and got['df_resid']==31


    joint=['Ealpha_point1','Ebeta_point1']+cov
    got_joint,_=aa.fit(d,aa.Y,joint,effect='Ealpha_minus_Ebeta',
                        contrast={'Ealpha_point1':1,'Ebeta_point1':-1})
    xj=np.column_stack([np.ones(len(d)),d[joint].to_numpy()]);cj=np.zeros(xj.shape[1]);cj[1:3]=[1,-1]
    direct_joint=manual_hc3(y,xj,cj)
    joint_differences={k:abs(got_joint[k]-direct_joint[k]) for k in direct_joint}
    assert all(v<1e-9 for v in joint_differences.values()),joint_differences

    negative=d.copy();negative[aa.Y]=-d[aa.Y]
    neg,_=aa.fit(negative,aa.Y,pred)
    assert abs(neg['beta']+got['beta'])<1e-12
    assert abs(neg['ci_low']+got['ci_high'])<1e-12
    bad=d.copy();bad['duplicate_S']=bad.S_point1
    assert aa.fit(bad,aa.Y,pred+['duplicate_S'])[0]['status']=='NOT_ESTIMABLE'
    assert aa.fit(d.iloc[:8],aa.Y,pred)[0]['status']=='NOT_ESTIMABLE'
    missing=d.copy();missing.loc[:2,'alpha_frac_hist']=np.nan
    hist,_=aa.fit(missing,aa.Y,pred+['alpha_frac_hist'])
    assert hist['n_donors']==35 and hist['n_missing']==3
    fallback={'analysis_branch':'source13_exploratory','protocol_scope':'source13_assay_adjusted'}
    f,_=aa.fit(d.iloc[:13],aa.Y,['S_point1']+aa.covariates(fallback))
    assert f['status']=='ESTIMATED' and f['df_resid']==9

    b=aa.bh_fixed_five([{'p':p} for p in [.001,.02,.03,np.nan,.2]])
    assert np.allclose([b[i]['q_BH_fixed_family5'] for i in [0,1,2,4]],[.005,.05,.05,.25])
    assert np.isnan(b[3]['q_BH_fixed_family5'])
    fixed=aa.all_fixed_models(d,gate)
    assert sum(r['analysis'].startswith('secondary_') for r in fixed)==5


    old=aa.BOOTSTRAP_REPS;aa.BOOTSTRAP_REPS=100
    loo,boot,bs=aa.donor_robustness(d,gate);aa.BOOTSTRAP_REPS=old
    assert len(loo)==38 and len(boot)==100 and bs['estimable_replicates']==100


    rng=np.random.default_rng(907)
    draw_path=aa.BASE/'tmp/synthetic_conditional_purity_draws.npz'
    pa=np.clip(d.alpha_mixture_fraction.to_numpy()[None,:]+rng.normal(0,.01,(500,len(d))),0,1)
    pb=np.clip(d.beta_mixture_fraction.to_numpy()[None,:]+rng.normal(0,.01,(500,len(d))),0,1)
    np.savez_compressed(draw_path,donors=d.donor.to_numpy(dtype=str),
                        alpha_mixture_fraction_draws=pa,beta_mixture_fraction_draws=pb)
    draw_rows,draw_summary=aa.conditional_purity_models(d,{**gate,'inputs':{'purity_draws':{'path':str(draw_path)}}})
    assert len(draw_rows)==500 and draw_summary['models']['primary_conditional_draw']['estimable_draws']==500

    try:aa.load_accepted_data({})
    except RuntimeError:pass
    else:raise AssertionError('Ungated functional parsing allowed')
    record={'status':'PASS_SYNTHETIC_ONLY_NO_ACTUAL_OUTCOME_FILES_READ',
            'checked_utc':datetime.now(timezone.utc).isoformat(),
            'primary_manual_HC3_t_absolute_differences':differences,
            'joint_contrast_manual_absolute_differences':joint_differences,
            'tests':['38donor_full_covariates_df31','13donor_fallback_df9',
                     'HC3_sandwich_and_Student_t_CDF_CI','formal_joint_coefficient_difference',
                     'sign_orientation','rank_and_df_failures','histology_missingness',
                     'fixed_five_test_BH','whole_donor_bootstrap_and_LOO',
                     '500_conditional_purity_draws','ungated_functional_parser_rejected'],
            'synthetic_primary_beta':got['beta'],'code_sha256':aa.sha(aa.__file__)}
    (aa.BASE/'SYNTHETIC_NUMERICAL_QA.json').write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record,indent=2))


if __name__=='__main__':main()
