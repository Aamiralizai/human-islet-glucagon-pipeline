from context import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
BLUE='#2878A2';ORANGE='#C35A36'
def output(fig,name):
 fig.tight_layout();fig.savefig(O/'figures'/(name+'.png'),dpi=220,bbox_inches='tight');fig.savefig(O/'figures'/(name+'.svg'),bbox_inches='tight');fig.savefig(O/'figures'/(name+'.pdf'),bbox_inches='tight');plt.close(fig)
def forest(ax,d,labels,xlabel):
 for i,r in enumerate(d.itertuples()):ax.errorbar(r.beta,i,xerr=[[r.beta-r.ci_low],[r.ci_high-r.beta]],fmt='o',c=BLUE)
 ax.axvline(0,color='gray',lw=.8);ax.set_yticks(range(len(d)),labels);ax.invert_yaxis();ax.set_xlabel(xlabel)
def main():
 s=read(O/'tables/construction_null_summary.tsv');fig,ax=plt.subplots(1,3,figsize=(11.5,3.5));lab=['Capacity only','Independent windows','Fitted covariance','Positive control']
 ax[0].barh(lab,s.congruence_axis1,color=BLUE);ax[0].set(xlim=(0,1),xlabel='Median first-axis Tucker congruence',title='A  Conventional trait axes');ax[0].invert_yaxis()
 ax[1].barh(lab,s.congruence_axis2,color=ORANGE);ax[1].set(xlim=(0,1),xlabel='Median second-axis Tucker congruence',title='B  Second axis is not recovered');ax[1].invert_yaxis()
 ax[2].scatter(s.true_SD,s.recovered_SD,color=BLUE);ax[2].plot([0,.22],[0,.22],'--',c='gray');ax[2].set(xlabel='True glucose-contrast SD',ylabel='Median recovered SD',title='C  Model recovery');output(fig,'Figure1_construction_null')
 t=read(O/'tables/T02_primary_and_matched_sensitivities.tsv');e=read(I/'content_and_severity_models.tsv');pc=read(I/'topic1_shared_output_models.tsv');fig,ax=plt.subplots(1,2,figsize=(10,4))
 parts=[t[(t.analysis==label)&(t.outcome=='log_aa_increment')] for label in ['all','all content matched clinical','all content adjusted','all quality adjusted','all alpha composition adjusted']]
 d=pd.concat(parts);forest(ax[0],d,['Full clinical (112)','Content sample (38)','+ Content (38)','+ Quality (112)','+ Alpha fraction (94)'],'AA slope per 10 mmol/mol HbA1c');ax[0].set_title('A  Matched and adjusted comparisons')
 d=pc[pc.analysis.isin(['full clinical','full clinical + late output','T2D clinical','T2D clinical + late output'])];forest(ax[1],d,['Full clinical (112)','Full + late output','T2D clinical (43)','T2D + late output'],'AA slope per 10 mmol/mol HbA1c');ax[1].set_title('B  Disjoint late-output sensitivity');output(fig,'Figure3_alternative_explanations')
 fig,ax=plt.subplots(1,2,figsize=(10,4));s=read(I/'topic5_simulation_summary.tsv');scenarios=['uncensored','true_censored','rounded_not_censored'];methods=['observed_mean','floor_half','phase_GLS','marginal_Tobit_cluster']
 for k,m in enumerate(methods):
  q=s[(s.method==m)&(s.target=='AA_mean')&(s.delta==0)].set_index('scenario').loc[scenarios]
  ax[0].errorbar(np.arange(3)+(k-1.5)*.04,q.coverage,yerr=1.96*q.coverage_MCSE,fmt='o-',label=m.replace('_',' '),ms=4,lw=1)
  q=s[(s.method==m)&(s.target=='early_minus_late')&(s.delta==0)].set_index('scenario').loc[scenarios];ax[1].errorbar(np.arange(3)+(k-1.5)*.04,q.rejection,yerr=1.96*q.rejection_MCSE,fmt='o-',ms=4,lw=1)
 for a in ax:a.set_xticks(range(3),['No floor','True floor','Rounding only'])
 ax[0].axhline(.95,c='gray',ls='--');ax[0].set(ylabel='95% interval coverage',title='A  AA association coverage',ylim=(.78,1.01));ax[0].legend(frameon=False,fontsize=7)
 ax[1].axhline(.05,c='gray',ls='--');ax[1].set(ylabel='Temporal false positive rate',title='B  Direct early-minus-late test');output(fig,'Figure5_measurement_benchmark')
if __name__=='__main__':main()
