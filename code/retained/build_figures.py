from context import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
BLUE='#2878A2';ORANGE='#C35A36';GRAY='#69757D'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
def out(fig,name):
 fig.tight_layout();fig.savefig(O/'figures'/(name+'.png'),dpi=220,bbox_inches='tight');fig.savefig(O/'figures'/(name+'.svg'),bbox_inches='tight');fig.savefig(O/'figures'/(name+'.pdf'),bbox_inches='tight');plt.close(fig)
def forest(ax,d,labels,xlabel):
 for k,r in enumerate(d.itertuples()):ax.errorbar(r.beta,k,xerr=[[r.beta-r.ci_low],[r.ci_high-r.beta]],fmt='o',c=BLUE,ms=5)
 ax.axvline(0,c='gray',lw=.8);ax.set_yticks(range(len(d)),labels);ax.set_xlabel(xlabel);ax.invert_yaxis();ax.xaxis.set_major_locator(MaxNLocator(4))
def main():
 F,J=frozen();L=read(R/'code/data/processed/perifusion_long.tsv.gz');g=L[(L.lab=='Penn')&(L.hormone=='glucagon')];v=g.pivot(index='donor',columns='fraction',values='value').reindex(J.index);wins={'Basal':(1,12),'AA':(14,43),'AA + G3':(45,63),'AA + G16.7':(65,83),'IBMX':(85,103),'Wash':(105,123),'KCl':(125,140)}
 for a,b in wins.values():v[list(range(a,b+1))]=v[list(range(a,b+1))].interpolate(axis=1,limit_direction='both')
 fig,ax=plt.subplots(2,1,figsize=(8.5,5.4),gridspec_kw={'height_ratios':[1,4]})
 for k,(name,(a,b)) in enumerate(wins.items()):ax[0].broken_barh([(a,b-a+1)],(.1,.8),facecolor=BLUE if k%2 else '#9DB8C6');ax[0].text((a+b)/2,.5,name,ha='center',va='center',fontsize=8)
 ax[0].set(xlim=(1,141),ylim=(0,1));ax[0].axis('off');ax[0].set_title('A  Retained Penn response windows',loc='left')
 for label,col in [('control',BLUE),('T2D',ORANGE)]:
  z=v.loc[J.index[J.group==label]];xx=z.columns;ax[1].plot(xx,z.median(),label=label+' (n='+str(len(z))+')',c=col);ax[1].fill_between(xx,z.quantile(.25),z.quantile(.75),color=col,alpha=.13)
 ax[1].set(xlim=(1,140),xlabel='Fraction (one minute per fraction)',ylabel='Glucagon (pg/100 islets/min)',title='B  Observed secretion across the sequential protocol');ax[1].legend(frameon=False);out(fig,'Figure1_protocol_and_profiles')

 T=read(O/'tables/T02_primary_and_matched_sensitivities.tsv');fig,ax=plt.subplots(1,2,figsize=(9,4))
 for label,col in [('control',BLUE),('T2D',ORANGE)]:
  z=J[J.group==label];ax[0].scatter((z.hba1c-2.15)*10.929,z.log_aa_increment,c=col,s=19,label=label,alpha=.75)
 ax[0].set(xlabel='HbA1c (mmol/mol)',ylabel='AA minus basal mean log(value + 2)',title='A  Observed donor contrasts');ax[0].legend(frameon=False)
 d=pd.concat([T[(T.analysis==s)&(T.outcome==y)] for s,y in [('all','log_aa_increment'),('T2D','log_aa_increment'),('all','canonical_aa'),('T2D','canonical_aa')]]);forest(ax[1],d,['Observed full (112)','Observed T2D (43)','Archived GLS full (112)','Archived GLS T2D (43)'],'Slope per 10 mmol/mol HbA1c');ax[1].set_title('B  Clinical adjustment and HC3 intervals');out(fig,'Figure2_primary_AA_association')

 X=np.column_stack([np.ones(len(J)),J[COV].values]);Y=np.log(v[range(14,44)].values+2)-np.log(v[range(1,13)].values+2).mean(1)[:,None];pinv=np.linalg.pinv(X);b=(pinv@Y)[1]*PER10;e=Y-X@(pinv@Y);h=np.sum(X*pinv.T,axis=1);se=np.sqrt(np.sum((pinv[1,:,None]*e/(1-h[:,None]))**2,axis=0))*PER10;rng=np.random.default_rng(SEED);draw=[]
 for _ in range(B):
  ix=rng.integers(len(J),size=len(J));draw.append(np.linalg.lstsq(X[ix],Y[ix],rcond=None)[0][1]*PER10)
 a=np.asarray(draw);crit=np.quantile(np.max(np.abs((a-b)/se),axis=1),.95);curve=pd.DataFrame(dict(fraction=range(14,44),beta=b,point_low=b-1.96*se,point_high=b+1.96*se,simultaneous_low=b-crit*se,simultaneous_high=b+crit*se));save(curve,'clinical_fraction_effect_curve.tsv')
 fig,ax=plt.subplots(1,2,figsize=(9,4));x=np.arange(3,33);ax[0].fill_between(x,curve.simultaneous_low,curve.simultaneous_high,color=BLUE,alpha=.15,label='Simultaneous 95% band');ax[0].plot(x,b,c=BLUE);ax[0].axhline(0,c='gray',lw=.8);ax[0].set(xlabel='Minutes after nominal AA switch',ylabel='AA-versus-basal slope per 10 mmol/mol',title='A  Timing is exploratory');ax[0].legend(frameon=False,fontsize=8)
 mi=read(O/'tables/T04_censoring_MI_seed_stability.tsv');d=mi[(mi['sample']=='all')&(mi.target=='early_minus_late')];primary=T[(T.analysis=='all')&(T.outcome=='log_early_minus_late_increment')];z=pd.concat([primary[['beta','ci_low','ci_high']],d[['beta','ci_low','ci_high']]],ignore_index=True);forest(ax[1],z,['Observed HC3','MI seed 17  20 iterations','MI seed 20261113  40 iterations','MI seed 20261114  40 iterations'],'Early minus late slope per 10 mmol/mol');ax[1].set_title('B  Direct phase-difference uncertainty');out(fig,'Figure3_temporal_uncertainty')

 a=read(O/'tables/T07_sorted_alpha_expression_corrected.tsv');a=a[a.phenotype=='log_aa_increment'].sort_values('gene');fig,ax=plt.subplots(figsize=(8.5,9.2));forest(ax,a,a.gene,'AA response SD per expression SD');ax.set_title('Sorted alpha-cell expression and AA contrast (gene-specific n=28-40)');ax.set_ylim(len(a)-.5,-.5)
 for tick in ax.get_yticklabels():
  if tick.get_text()=='CACNA1C':tick.set_fontweight('bold')
 out(fig,'Figure4_corrected_expression')
 fig,ax=plt.subplots(1,2,figsize=(10,4));s=read(I/'topic5_simulation_summary.tsv');names=['observed_mean','floor_half','phase_GLS','marginal_Tobit_cluster'];labels=['Observed','Half-floor','Phase GLS','Censored + donor SE'];colors=[BLUE,ORANGE,'#688B4E','#7C6197']
 for k,m in enumerate(names):
  z=s[(s.method==m)&(s.target=='AA_mean')&(s.delta==0)].set_index('scenario').loc[['uncensored','true_censored','rounded_not_censored']];ax[0].errorbar(np.arange(3)+(k-1.5)*.045,z.coverage,yerr=1.96*z.coverage_MCSE,fmt='o-',c=colors[k],label=labels[k],ms=4,lw=1)
 ax[0].axhline(.95,c='gray',ls='--',lw=.8);ax[0].set_xticks(range(3),['No floor','True floor','Rounding only']);ax[0].set(ylim=(.78,1),ylabel='95% interval coverage',title='A  Controlled AA-slope benchmark');ax[0].legend(frameon=False,fontsize=7,loc='lower left')
 p=read(O/'tables/T11_corrected_prediction.tsv').iloc[1:];z=p.rename(columns={'delta_R2':'beta','delta_R2_ci_low':'ci_low','delta_R2_ci_high':'ci_high'});forest(ax[1],z,['AA log contrast','AA native increment','Glucose contrast','Inhibition index','Low-glucose AUC'],'Change in internal CV R-squared');ax[1].set_title('B  Increment over clinical baseline');out(fig,'Figure5_benchmark_and_prediction')

 fig,ax=plt.subplots(1,2,figsize=(9,3.8));t=read(I/'topic1_shared_output_models.tsv');d=t[t.analysis.isin(['full clinical','full clinical + late output','T2D clinical','T2D clinical + late output'])];forest(ax[0],d,['Full clinical','Full + late output','T2D clinical','T2D + late output'],'AA slope per 10 mmol/mol');ax[0].set_title('A  Disjoint late-output sensitivity')
 z=J.dropna(subset=['ln_content']);ax[1].scatter(z.hba1c,z.content,c=np.where(z.group=='T2D',ORANGE,BLUE),s=23);ax[1].set(yscale='log',xlabel='HbA1c (%)',ylabel='Glucagon content (pg/islet)',title='B  Available content subset (n=38)');out(fig,'SupplementFigure1_shared_output_content')
 H=read(O/'tables/hormone_release_donors.tsv');fig,ax=plt.subplots(1,2,figsize=(9,3.8))
 for a,y,x,title in [(ax[0],'log_aa_increment','ins_AA','A  Full AA contrasts'),(ax[1],'log_early_increment','ins_early','B  Early AA contrasts')]:
  for label,col in [('control',BLUE),('T2D',ORANGE)]:
   z=H[H.group==label];a.scatter(z[x],z[y],c=col,s=20,label=label,alpha=.7)
  a.set(xlabel='Insulin shifted-log contrast',ylabel='Glucagon shifted-log contrast',title=title);a.legend(frameon=False,fontsize=8)
 out(fig,'SupplementFigure2_matched_hormones')
 V=read(I/'topic2_donor_features.tsv');V=V[V.recorded_covariates_complete&V.standard_protocol];vL=L[(L.lab=='Vanderbilt')&(L.hormone=='glucagon')&L.donor.isin(V.donor)&L.fraction.between(1,21)];fig,ax=plt.subplots(1,2,figsize=(9,3.8))
 for a,scale,ylab in zip(ax,['value','value_pct_content'],['Glucagon (pg/100 IEQ/min)','Glucagon (% content/min)']):
  for label,col in [('control',BLUE),('T2D',ORANGE)]:
   z=vL[vL.donor.isin(V.loc[V.group==label,'donor'])].pivot(index='donor',columns='fraction',values=scale);a.plot(z.columns,z.T,c=col,alpha=.07,lw=.5);a.plot(z.columns,z.median(),c=col,label=label+' median',lw=2)
  a.set(xlabel='Fraction (three minutes per fraction)',ylabel=ylab);a.legend(frameon=False,fontsize=8)
 out(fig,'SupplementFigure3_recovery')
 fig,ax=plt.subplots(1,2,figsize=(9,3.8));c=read(O/'tables/T03_censor_prevalence.tsv');c=c[c.stratification=='diagnosis'];labs=['basal','first3_retained_AA','AA']
 for k,(label,col) in enumerate([('control',BLUE),('T2D',ORANGE)]):
  a=c[c.stratum==label].set_index('window').loc[labs];ax[0].bar(np.arange(3)+(k-.5)*.28,a.donors_flagged/a.n_donors,width=.28,color=col,label=label)
 ax[0].set_xticks(range(3),['Basal','First 3 AA','All AA']);ax[0].set_ylabel('Fraction of donors with inferred flags');ax[0].legend(frameon=False,fontsize=8);s=read(O/'tables/T03_offset_baseline_floor_sensitivities.tsv');s=s[s.analysis=='fixed offset/basal sensitivity']
 for label in ['basal1-12','basal8-12']:
  z=s[s.baseline==label];ax[1].plot(z.offset,z.beta,'o-',label=label)
 ax[1].axhline(0,c='gray',lw=.8);ax[1].set(xlabel='Fixed glucagon log offset',ylabel='AA slope per 10 mmol/mol');ax[1].legend(frameon=False,fontsize=8);out(fig,'SupplementFigure4_censoring_sensitivities')
 ex=read(I/'topic4_external_models.tsv');fig,ax=plt.subplots(figsize=(8.5,3.4));d=ex[ex.analysis.isin(['primary_5mM adjusted function ~ score','5mM_min1 adjusted function ~ score','1mM adjusted function ~ score','10mM adjusted function ~ score'])];forest(ax,d,['5 mM primary (14 donors)','5 mM min 1 cell (21)','1 mM (20)','10 mM (17)'],'Functional association per equal-gene mean-z score');out(fig,'SupplementFigure5_external_programme')
 a=read(O/'tables/T08_whole_islet_modalities_AA.tsv');fig,ax=plt.subplots(1,2,figsize=(10,4))
 for aa,mod,title in [(ax[0],'oxygen','Whole-islet oxygen features'),(ax[1],'calcium','Whole-islet calcium features')]:
  z=a[a.modality==mod];forest(aa,z,z.feature.str.replace('_',' '),'AA response SD per feature SD');aa.set_title(title)
 out(fig,'SupplementFigure6_whole_islet_modalities');print('Built 5 main and 6 supplementary figures',flush=True)
if __name__=='__main__':main()
