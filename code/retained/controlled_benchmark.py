from common import *
from scipy.optimize import minimize
from scipy.special import log_ndtr
from scipy.optimize._numdiff import approx_derivative
import time,json,argparse
T=42;N=112;PH=np.r_[np.zeros(12,int),np.ones(5,int),np.full(12,2),np.full(13,3)];K=4
TARGET=np.array([[-1,5/30,12/30,13/30],[0,1,0,-1.]])
FR=np.r_[np.arange(1,13),np.arange(14,44)];MU=np.r_[np.full(12,2.5),3.1+.5*np.exp(-np.arange(3,33)/6)]
def likelihood(p,y,flag,limit,x,details=False):
 n=len(x);sigma=np.exp(p[-1]);eta=p[:T][None,:]+x[:,None]*p[T:T+K][PH];res=(y-eta)/sigma;a=(limit-eta)/sigma
 lp=log_ndtr(a);lam=np.exp(-.5*a*a-.5*np.log(2*np.pi)-lp)
 ll=np.where(flag,lp,-.5*res*res-p[-1]-.5*np.log(2*np.pi))
 g=np.where(flag,-lam/sigma,res/sigma);gs=np.where(flag,-a*lam,res*res-1)
 grad=np.r_[g.sum(0),[np.sum(g[:,PH==k]*x[:,None]) for k in range(K)],gs.sum()]
 if not details:return -ll.mean(),-grad/(n*T)
 kk=lam*(a+lam);w=np.where(flag,kk,1.)/sigma**2;v=np.where(flag,(a*kk-lam)/sigma,2*res/sigma);h=np.where(flag,a*a*kk-a*lam,2*res*res)
 H=np.zeros((T+K+1,T+K+1));H[:T,:T]=np.diag(w.sum(0))
 for k in range(K):
  ix=np.where(PH==k)[0];u=(w[:,ix]*x[:,None]).sum(0);H[ix,T+k]=u;H[T+k,ix]=u;H[T+k,T+k]=np.sum(w[:,ix]*x[:,None]**2);H[T+k,-1]=H[-1,T+k]=np.sum(v[:,ix]*x[:,None])
 H[:T,-1]=H[-1,:T]=v.sum(0);H[-1,-1]=h.sum()
 S=np.column_stack([g,np.column_stack([np.sum(g[:,PH==k]*x[:,None],axis=1) for k in range(K)]),gs.sum(1)])
 return H,S
def tobit(y,flag,limit,x):
 X=np.column_stack([np.ones(len(x)),x]);b=np.linalg.lstsq(X,y,rcond=None)[0];bp=np.array([b[1,PH==k].mean() for k in range(K)]);mt=y.mean(0)-x.mean()*bp[PH];sg=np.std(y-mt-x[:,None]*bp[PH]);p=np.r_[mt,bp,np.log(max(.05,sg))]
 f=minimize(likelihood,p,args=(y,flag,limit,x),jac=True,method='L-BFGS-B',options={'ftol':1e-12,'gtol':1e-7,'maxiter':350})
 if not f.success or np.max(np.abs(f.jac))>1e-5:raise ValueError('optimizer:'+f.message)
 H,S=likelihood(f.x,y,flag,limit,x,True);inv=np.linalg.inv(H);V=inv@S.T@S@inv*len(x)/(len(x)-1);C=np.column_stack([np.zeros((2,T)),TARGET,np.zeros(2)])
 return C@f.x,np.sqrt(np.maximum(0,np.diag(C@V@C.T)))
def donor_model(y,x,W=None):
 if W is None:W=np.column_stack([np.mean(y[:,PH==k],axis=1) for k in range(K)])
 else:W=y@W.T
 X=np.column_stack([np.ones(len(x)),x]);pinv=np.linalg.pinv(X);coef=pinv@W;e=W-X@coef;h=(X*pinv.T).sum(1);u=pinv[1,:,None]*e/(1-h[:,None]);V=u.T@u
 return TARGET@coef[1],np.sqrt(np.diag(TARGET@V@TARGET.T))
def gls(y,x):
 X=np.column_stack([np.ones(len(x)),x]);b=np.linalg.lstsq(X,y,rcond=None)[0];e=y-X@b;rho=float(np.clip(np.sum(e[:,1:]*e[:,:-1])/np.sum(e[:,:-1]**2),0,.98));omega=rho**np.abs(FR[:,None]-FR[None,:]);A=np.eye(K)[PH];iv=np.linalg.inv(omega);W=np.linalg.solve(A.T@iv@A,A.T@iv)
 return donor_model(y,x,W)
def generate(seed,delta,scenario):
 rng=np.random.default_rng(seed);x=rng.normal(size=N);bp=np.array([-.04,-.14+delta*25/30,-.14-delta*5/30,-.14-delta*5/30]);err=rng.normal(size=(N,T));rho=.8
 for t in range(1,T):err[:,t]=rho**(FR[t]-FR[t-1])*err[:,t-1]+np.sqrt(1-rho**(2*(FR[t]-FR[t-1])))*err[:,t]
 z=MU+x[:,None]*bp[PH]+rng.normal(0,.3,size=(N,1))+rng.normal(0,.10,size=(N,K))[:,PH]+.18*err;q=np.exp(z)-2
 if q.min()<=0:raise ValueError('nonpositive simulated latent concentration')
 limit=np.full_like(z,np.log(13.));flag=np.zeros_like(z,dtype=bool)
 if scenario=='uncensored':obs=z.copy()
 elif scenario=='true_censored':flag=z<=limit;obs=np.maximum(z,limit)
 elif scenario=='rounded_not_censored':
  q=np.maximum(2,np.round(q/2)*2);obs=np.log(q+2);limit=obs.copy()
  for i in range(N):
   vv,nn=np.unique(q[i],return_counts=True);candidates=[v for v,n in zip(vv,nn) if n>=5 and np.mean(q[i]<v)<=.15]
   if candidates:flag[i]=q[i]==min(candidates)
 else:raise ValueError(scenario)
 return x,z,obs,flag,limit
def run_one(seed,delta,scenario):
 x,z,y,flag,limit=generate(seed,delta,scenario);out=[]
 variants={'observed_mean':lambda:donor_model(y,x),'floor_half':lambda:donor_model(np.where(flag,np.log((np.exp(y)-2)/2+2),y),x),'phase_GLS':lambda:gls(y,x),'marginal_Tobit_cluster':lambda:tobit(y,flag,limit,x)}
 for method,fun in variants.items():
  try:b,se=fun();error=''
  except Exception as e:b=se=np.full(2,np.nan);error=str(e)
  for j,(name,truth) in enumerate([('AA_mean',-.10),('early_minus_late',delta)]):out.append(dict(seed=seed,scenario=scenario,delta=delta,method=method,target=name,truth=truth,estimate=b[j],se=se[j],flag_rate=flag.mean(),error=error))
 return out
def main():
 parser=argparse.ArgumentParser();parser.add_argument('--pilot',action='store_true');parser.add_argument('--reps',type=int,default=200);args,_=parser.parse_known_args();start=time.time()
 x,z,y,flag,l=generate(SEED,-.06,'true_censored');p=np.r_[MU,[-.04,-.19,-.13,-.13],np.log(.36)];num=approx_derivative(lambda a:likelihood(a,y,flag,l,x)[0],p,method='3-point').ravel();ana=likelihood(p,y,flag,l,x)[1];H,S=likelihood(p,y,flag,l,x,True);hn=approx_derivative(lambda a:likelihood(a,y,flag,l,x)[1],p,method='3-point')*(N*T)
 check={'max_gradient_difference':float(np.max(np.abs(num-ana))),'max_Hessian_difference':float(np.max(np.abs(hn-H))),'source_n':N,'fractions':FR.tolist(),'phase_sizes':[int((PH==k).sum()) for k in range(K)],'reps':args.reps,'pilot':args.pilot,'DGP':'normal marginal shifted-log; common time means; donor intercept SD .3, phase SD .1, residual SD .18; AR .8; clinical x~N(0,1); three measurement scenarios; temporal delta 0 or -.06','true_censor_limit_native':11,'round_width_native':2,'Tobit':'42 time intercepts, 4 phase-by-x slopes, common marginal sigma; donor cluster sandwich N/(N-1); no independence SE','GLS':'estimated AR working covariance and four phase clinical slopes; HC3 across donors'}
 assert check['max_gradient_difference']<1e-6 and check['max_Hessian_difference']<1e-3
 if args.pilot:
  rows=run_one(SEED,-.06,'true_censored');check['seconds']=time.time()-start;print(json.dumps(check,indent=2));print(pd.DataFrame(rows).to_string(index=False));(O/'topic5_pilot_checks.json').write_text(json.dumps(check,indent=2));return
 rows=[]
 for scenario in ['uncensored','true_censored','rounded_not_censored']:
  for delta in [0.,-.06]:
   for rep in range(args.reps):rows.extend(run_one(SEED+rep,delta,scenario))
   print('completed',scenario,delta,'elapsed',round(time.time()-start,1),flush=True)
 d=pd.DataFrame(rows);save(d,'topic5_simulation_draws.tsv');summ=[]
 for (sc,de,me,ta),g in d.groupby(['scenario','delta','method','target']):
  a=g.dropna(subset=['estimate','se']);truth=a.truth.iloc[0] if len(a) else g.truth.iloc[0];coverage=np.mean(np.abs(a.estimate-truth)<=1.96*a.se);reject=np.mean(np.abs(a.estimate)>1.96*a.se)
  summ.append(dict(scenario=sc,delta=de,method=me,target=ta,truth=truth,reps=len(g),valid=len(a),failures=len(g)-len(a),bias=np.mean(a.estimate-truth),RMSE=np.sqrt(np.mean((a.estimate-truth)**2)),mean_SE=a.se.mean(),empirical_SD=a.estimate.std(),coverage=coverage,rejection=reject,coverage_MCSE=np.sqrt(coverage*(1-coverage)/max(1,len(a))),rejection_MCSE=np.sqrt(reject*(1-reject)/max(1,len(a))),mean_flag_rate=g.flag_rate.mean()))
 s=pd.DataFrame(summ);save(s,'topic5_simulation_summary.tsv');check['seconds']=time.time()-start;(O/'topic5_benchmark_configuration.json').write_text(json.dumps(check,indent=2))

 t=np.arange(3,33);tau=7.;S0=6.;A0=18.;delay0=1.;curve=S0+A0*np.exp(-(t-delay0)/tau);prof=[]
 for delay in np.linspace(0,2.9,60):
  A=A0*np.exp((delay0-delay)/tau);q=S0+A*np.exp(-(t-delay)/tau);prof.append(dict(delay_min=delay,amplitude=A,RSS=np.sum((q-curve)**2)))
 save(prof,'topic5_delay_amplitude_profile.tsv');D=np.column_stack([np.exp(-(t-delay0)/tau),A0/tau*np.exp(-(t-delay0)/tau)]);sv=np.linalg.svd(D,compute_uv=False);check['delay_amplitude_jacobian_singular_values']=sv.tolist();(O/'topic5_benchmark_configuration.json').write_text(json.dumps(check,indent=2))
 fig,ax=plt.subplots(1,2,figsize=(10,3.8));colors=['#2878A2','#C35A36','#688B4E','#7C6197']
 for k,me in enumerate(s.method.unique()):
  q=s[(s.method==me)&(s.target=='early_minus_late')&(s.delta==0)];ax[0].plot(range(3),q.set_index('scenario').loc[['uncensored','true_censored','rounded_not_censored'],'rejection'],marker='o',label=me,color=colors[k])
 ax[0].axhline(.05,c='gray',ls='--');ax[0].set_xticks(range(3),['Uncensored','True floor','Rounding only']);ax[0].set_ylabel('False positive rate: temporal contrast');ax[0].legend(fontsize=8,frameon=False)
 q=pd.DataFrame(prof);ax[1].plot(q.delay_min,q.amplitude,c='#2878A2');ax[1].set(xlabel='Assumed unknown delay (min)',ylabel='Equally fitting exponential amplitude');fig.tight_layout();figsave(fig,'figure3_methods_and_identifiability')
 print('Done',round(time.time()-start,1),'seconds; failures',int(s.failures.sum()))
if __name__=='__main__':main()
