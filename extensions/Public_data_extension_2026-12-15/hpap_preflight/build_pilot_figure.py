"""Eight-panel private pilot figure; reads saved results and fits no models."""
from pathlib import Path
import hashlib,json,sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,FancyArrowPatch
from matplotlib.ticker import MaxNLocator
from PIL import Image

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
FIG=BASE/'figures';QA=BASE/'qa'
FIG.mkdir(exist_ok=True);QA.mkdir(exist_ok=True)
paths={
 'external_summary':BASE/'external_signature/derived/signature_derivation_summary.json',
 'external_metadata':BASE/'external_signature/derived/external_de_metadata.json',
 'external_de3':BASE/'external_signature/derived/DE_M3KD_vs_SCR.tsv',
 'external_de14':BASE/'external_signature/derived/DE_M14KD_vs_SCR.tsv',
 'external_signature':BASE/'external_signature/derived/frozen_external_signature.tsv',
 'gene_measurability':BASE/'results/programme_gene_measurability.tsv',
 'gate':BASE/'qa/programme_measurability_gate.json',
 'features':BASE/'results/programme_donor_features.tsv',
 'quality':BASE/'results/programme_quality_diagnostics.tsv',
 'models':BASE/'results/programme_models.tsv',
 'partial_residuals':BASE/'results/primary_partial_residuals.tsv',
 'leave_one_out':BASE/'results/leave_one_donor_out.tsv',
 'reliability_draws':HERE/'cell_reliability_by_draw.tsv',
 'reliability_summary':HERE/'cell_reliability_summary.json',
}
sha=lambda p:hashlib.file_digest(p.open('rb'),'sha256').hexdigest()
input_hashes={name:dict(path=str(p),sha256=sha(p)) for name,p in paths.items()}
read=lambda name:json.loads(paths[name].read_text(encoding='utf-8-sig'))
external=read('external_summary');emd=read('external_metadata');gate=read('gate');reliability=read('reliability_summary')
de3=pd.read_csv(paths['external_de3'],sep='\t').set_index('mouse_ensembl')
de14=pd.read_csv(paths['external_de14'],sep='\t').set_index('mouse_ensembl')
de=de3[['logFC']].rename(columns={'logFC':'M3_logFC'}).join(de14[['logFC']].rename(columns={'logFC':'M14_logFC'}),how='inner')
signature=pd.read_csv(paths['external_signature'],sep='\t').set_index('mouse_ensembl')
meas=pd.read_csv(paths['gene_measurability'],sep='\t')
features=pd.read_csv(paths['features'],sep='\t')
primary_features=features.loc[features.primary_molecular_eligible].copy()
quality=pd.read_csv(paths['quality'],sep='\t').set_index('variable')
models=pd.read_csv(paths['models'],sep='\t')
primary=models.loc[models.analysis.str.startswith('PRIMARY:')].iloc[0]
partials=pd.read_csv(paths['partial_residuals'],sep='\t')
loo=pd.read_csv(paths['leave_one_out'],sep='\t').sort_values('excluded_donor')
draws=pd.read_csv(paths['reliability_draws'],sep='\t')
assert len(primary_features)==len(partials)==37 and int(primary.n)==37
assert len(de)==emd['genes_retained']==14135 and len(signature)==63
assert meas.human_measurable.sum()==46 and gate['measurable_arms']=={'down':36,'up':10}
assert primary.method=='OLS_HC3_t' and primary.ci_low<0<primary.ci_high
assert len(draws)==100 and len(loo)==37 and set(partials.donor)==set(primary_features.donor)

plt.rcParams.update({
 'font.family':'Arial','font.size':9.2,'axes.titlesize':10.8,'axes.titleweight':'bold',
 'axes.labelsize':9.2,'xtick.labelsize':8.6,'ytick.labelsize':8.6,
 'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,
 'xtick.major.width':.7,'ytick.major.width':.7,'xtick.major.size':3,'ytick.major.size':3,
 'svg.fonttype':'none','savefig.facecolor':'white','figure.facecolor':'white',
 'text.color':'#182B3C','axes.labelcolor':'#182B3C','axes.edgecolor':'#596B79',
 'xtick.color':'#596B79','ytick.color':'#596B79','legend.frameon':False,
})
C={'ink':'#182B3C','blue':'#2C5F9A','teal':'#168782','plum':'#9A577A',
   'control':'#4C8894','T2D':'#C57641','grey':'#8795A1','light':'#E8EDF1','pale':'#F4F7FA'}
fig,axes=plt.subplots(4,2,figsize=(13.2,15.8))
fig.subplots_adjust(left=.073,right=.975,top=.927,bottom=.075,hspace=.67,wspace=.58)
fig.text(.073,.981,'An externally anchored α-cell programme: public-data pilot',fontsize=16,fontweight='bold',va='top')
fig.text(.073,.956,'Mouse knockdown signature, donor-level human AA response, and measurement diagnostics',fontsize=10.5,color='#526675',va='top')
def panel(ax,letter,title):
    ax.set_title(title,loc='left',pad=12)
    ax.text(-.13,1.14,letter,transform=ax.transAxes,fontsize=14,fontweight='bold',va='top',ha='left')
    ax.tick_params(direction='out')
def note(ax,x,y,text,**kw):
    return ax.text(x,y,text,transform=ax.transAxes,fontsize=8.5,
                   bbox=dict(boxstyle='round,pad=.35',facecolor='white',edgecolor='none',alpha=.94),**kw)


ax=axes[0,0];panel(ax,'A','Independent signature derivation; within-HPAP test')
ax.set_axis_off()
def box(x,y,w,h,text,edge,face):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.012,rounding_size=.025',
                              transform=ax.transAxes,linewidth=1,edgecolor=edge,facecolor=face))
    ax.text(x+w/2,y+h/2,text,transform=ax.transAxes,ha='center',va='center',fontsize=8.7,linespacing=1.35)
left=[f'Mouse αTC1-6 RNA-seq\nControl n={emd["group_counts"]["SCR"]} · METTL3 KD n={emd["group_counts"]["M3KD"]}\nMETTL14 KD n={emd["group_counts"]["M14KD"]}',
      f'{external["shared_direction_FDR_and_effect_pass"]} concordant DE genes\n{external["eligible_mapped_genes"]} mapped eligible genes',
      f'{external["selected_genes"]} frozen mapped genes\n13 up · 50 down']
right=[f'{gate["n_all_annotated_donors"]} annotated HPAP RNA donors\nSeparate human-islet resource',
       f'{gate["n_functionally_linked"]} donors linked to AA response\n25 controls · 13 T2D',
       f'{gate["n_primary_molecular"]} primary donors with ≥50 α cells\n25 controls · 12 T2D']
for x,texts,col in [(.015,left,C['teal']),(.545,right,C['blue'])]:
    for y,t in zip([.74,.43,.12],texts):box(x,y,.44,.22,t,col,C['pale'])
    for y in [.69,.38]:
        ax.add_patch(FancyArrowPatch((x+.22,y+.035),(x+.22,y-.025),transform=ax.transAxes,
                                    arrowstyle='-|>',mutation_scale=10,color=C['grey'],lw=1))
ax.text(.5,.015,'External programme fixed before the human outcome test',transform=ax.transAxes,
        ha='center',va='bottom',fontsize=8.2,color='#526675')


ax=axes[0,1];panel(ax,'B','Concordant effects in the external knockdowns')
ax.hexbin(de.M3_logFC,de.M14_logFC,gridsize=48,bins='log',cmap='Greys',mincnt=1,linewidths=0,alpha=.72)
lim=float(np.ceil(max(de.abs().max())*1.08*2)/2)
ax.plot([-lim,lim],[-lim,lim],ls=':',lw=.8,color='#A8B2BA',zorder=1)
ax.axhline(0,lw=.6,color='#C6CED5');ax.axvline(0,lw=.6,color='#C6CED5')
for arm,color in [('up',C['teal']),('down',C['plum'])]:
    p=de.loc[signature.index[signature.arm.eq(arm)]]
    ax.scatter(p.M3_logFC,p.M14_logFC,s=19,c=color,edgecolor='white',linewidth=.35,zorder=3,
               label=f'Frozen {arm} genes ({len(p)})')
ax.set(xlim=(-lim,lim),ylim=(-lim,lim),xlabel='METTL3 KD versus control (log2 fold change)',
       ylabel='METTL14 KD versus control (log2 fold change)')
ax.legend(loc='upper left',fontsize=8.1,handletextpad=.3)
note(ax,.98,.035,f'{len(de):,} expressed genes\nContrasts share the control samples',ha='right',va='bottom')


ax=axes[1,0];panel(ax,'C','63 frozen genes → 46 measurable human genes')
for y,arm,color in [(1,'up',C['teal']),(0,'down',C['plum'])]:
    selected=int(meas.arm.eq(arm).sum());measurable=int((meas.arm.eq(arm)&meas.human_measurable).sum())
    frac=measurable/selected
    ax.barh(y,frac,height=.40,color=color)
    ax.barh(y,1-frac,left=frac,height=.40,color=C['light'])
    ax.text(frac/2,y,f'{measurable} measurable',ha='center',va='center',color='white',fontsize=9,fontweight='bold')
    ax.text(frac+(1-frac)/2,y,f'{selected-measurable}',ha='center',va='center',fontsize=9,color=C['ink'])
ax.set(yticks=[1,0],yticklabels=['Up arm (13)','Down arm (50)'],xlim=(0,1),ylim=(-.6,1.6),
       xlabel='Fraction of each frozen programme arm')
ax.set_xticks([0,.25,.5,.75,1],['0','0.25','0.50','0.75','1.00'])
ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
note(ax,.02,.02,'Measurable: CPM >1 in ≥20% of the 37 primary donors',va='bottom')


ax=axes[1,1];panel(ax,'D','Programme score covaries with RNA detection')
for group,color,marker,label in [('control',C['control'],'o','Control'),('T2D',C['T2D'],'D','T2D')]:
    p=primary_features.loc[primary_features.group.eq(group)]
    ax.scatter(p.median_nFeature_RNA,p.programme_z,s=28,color=color,marker=marker,
               edgecolor='white',linewidth=.5,label=f'{label} (n={len(p)})',alpha=.9)
ax.set(xlabel='Median detected genes per α cell',ylabel='Knockdown-like programme score (SD units)')
ax.legend(loc='lower right',bbox_to_anchor=(1,.18),fontsize=8.1)
rho=float(quality.loc['median_nFeature_RNA','spearman_rho'])
note(ax,.98,.035,f'Spearman ρ = {rho:.3f}\nn = 37 donors',ha='right',va='bottom')
ax.yaxis.set_major_locator(MaxNLocator(5))


ax=axes[2,0];panel(ax,'E','Primary adjusted AA association is inconclusive')
for group,color,marker in [('control',C['control'],'o'),('T2D',C['T2D'],'D')]:
    p=partials.loc[partials.group.eq(group)]
    ax.scatter(p.exposure_residual,p.outcome_residual,s=31,color=color,marker=marker,edgecolor='white',linewidth=.5)
x=np.array([partials.exposure_residual.min()-.08,partials.exposure_residual.max()+.08])
ax.plot(x,float(primary.beta)*x,color=C['blue'],lw=1.6)
ax.axhline(0,color='#C6CED5',lw=.7);ax.axvline(0,color='#C6CED5',lw=.7)
ax.set(xlabel='Programme residual (original score SD units)',
       ylabel='AA-response residual\n[mean log(glucagon + 2) increment]')
note(ax,.02,.03,f'β = {primary.beta:.3f}\n95% CI [{primary.ci_low:.3f}, {primary.ci_high:.3f}]\nHC3–t p = {primary.p:.3f}; n = {int(primary.n)}',ha='left',va='bottom')


ax=axes[2,1];panel(ax,'F','Fixed sensitivity models retain uncertainty')
forest=models.loc[models.outcome.eq('log_aa_increment')&models.status.eq('ok')].copy()
labels={
 'PRIMARY: clinical + detection + chemistry':'Primary: clinical + technical',
 'SENSITIVITY: clinical only':'Clinical covariates only',
 'SENSITIVITY: additional RNA count and mitochondrial QC':'+ UMI and mitochondrial QC',
 'SENSITIVITY: all linked donors including low cell count':'All linked donors',
 'SENSITIVITY: mean-log expression programme':'Mean-log expression score',
 'SENSITIVITY: Huber regression':'Huber (H1; normal CI)',
}
assert len(forest)==6 and set(forest.analysis)==set(labels)
forest['label']=forest.analysis.map(labels)
y=np.arange(len(forest))[::-1]
for yy,(_,r) in zip(y,forest.iterrows()):
    color=C['blue'] if r.analysis.startswith('PRIMARY:') else C['grey']
    marker='D' if r.method=='Huber_H1' else 'o'
    ax.errorbar(r.beta,yy,xerr=[[r.beta-r.ci_low],[r.ci_high-r.beta]],fmt=marker,
                markersize=5.5,color=color,elinewidth=1.3,capsize=2.5)
    ax.text(.385,yy,f'n={int(r.n)}',ha='right',va='center',fontsize=8.2,color='#526675')
ax.axvline(0,color='#A8B2BA',ls='--',lw=.9)
ax.set(yticks=y,yticklabels=forest.label,xlim=(-.40,.40),ylim=(-.65,len(forest)-.35),
       xlabel='AA increment change per programme SD')
ax.tick_params(axis='y',length=0,labelsize=8.2)
ax.spines['left'].set_visible(False)
ax.xaxis.set_major_locator(MaxNLocator(5))


ax=axes[3,0];panel(ax,'G','Donor-omission estimates span zero')
positions=np.arange(1,len(loo)+1)
ax.scatter(positions,loo.beta,s=24,color=C['blue'],edgecolor='white',linewidth=.35,zorder=3)
ax.axhline(float(primary.beta),lw=1.1,color=C['blue'],label='Full-sample estimate')
ax.axhline(0,lw=.9,ls='--',color='#8B969F')
ax.set(xlim=(.2,len(loo)+.8),ylim=(-.145,.06),xlabel='Omitted donor (ordered by identifier)',
       ylabel='AA coefficient per programme SD')
ax.set_xticks([1,10,20,30,37]);ax.legend(loc='lower left',fontsize=8.2)
note(ax,.97,.97,f'37 omission fits; n=36 each\nβ range [{loo.beta.min():.3f}, {loo.beta.max():.3f}]',ha='right',va='top')
ax.yaxis.set_major_locator(MaxNLocator(6))


ax=axes[3,1];panel(ax,'H','Finite-cell sampling limits score stability')
vals=[draws.pearson.to_numpy(),draws.spearman.to_numpy()]
box=ax.boxplot(vals,positions=[1,2],widths=.34,whis=(0,100),patch_artist=True,
               tick_labels=['Pearson','Spearman'],showfliers=False,
               medianprops=dict(color=C['ink'],linewidth=1.4),
               boxprops=dict(edgecolor=C['blue'],linewidth=1),
               whiskerprops=dict(color=C['blue'],linewidth=.9),capprops=dict(color=C['blue'],linewidth=.9))
for patch in box['boxes']:patch.set_facecolor('#DCE7F2')
jitter=np.random.default_rng(9815)
for pos,values in zip([1,2],vals):
    ax.scatter(pos+jitter.uniform(-.12,.12,len(values)),values,s=9,color=C['blue'],alpha=.32,linewidth=0,zorder=1)
    ax.text(pos,.965,f'Median {np.median(values):.3f}',ha='center',va='top',fontsize=8.6,fontweight='bold')
ax.set(ylim=(0,1),xlim=(.5,2.5),ylabel='Correlation with full-cell donor scores')
note(ax,.5,.025,f'100 resamples × 50 α cells per donor; 37 donors\nConditional cell-sampling ICC = {reliability["conditional_finite_cell_sampling_ICC"]:.3f}',ha='center',va='bottom')

fig.text(.073,.030,'Exploratory private pilot. The mouse-derived programme is not a measurement of human m6A or a demonstrated mechanism.',
         fontsize=9.2,color='#526675',va='bottom')
fig.text(.073,.014,'The human test uses the same HPAP cohort; finite-cell resampling is conditional on stored cells and is not biological replication.',
         fontsize=8.7,color='#526675',va='bottom')

stem='Figure_public_extension_pilot_A_H'
svg=FIG/(stem+'.svg');png=FIG/(stem+'.png');preview=QA/(stem+'_preview125dpi.png')
fig.savefig(svg,format='svg')
fig.savefig(png,dpi=300)
fig.savefig(preview,dpi=125)

with Image.open(png) as im:
    w,h=im.size
    xcuts=[0,int(.49*w),w]
    ycuts=[int(.05*h),int(.275*h),int(.50*h),int(.725*h),int(.97*h)]
    crops=[]
    for row in range(4):
        for col in range(2):
            letter=chr(65+row*2+col)
            crop=QA/f'{stem}_panel_{letter}_300dpi.png'
            im.crop((xcuts[col],ycuts[row],xcuts[col+1],ycuts[row+1])).save(crop)
            crops.append(str(crop))
caption=f'''Figure. External programme derivation, the within-HPAP functional test, and finite-cell diagnostics. This private exploratory pilot does not replace any r4 submission figure.

A, External αTC1-6 RNA-seq: three scramble-control, four METTL3-knockdown and four METTL14-knockdown samples. The fixed re-derivation retained 244 concordant FDR/effect-size-qualified genes, 185 mapped eligible genes and 63 frozen programme genes. The human resource contains 65 RNA donors; 38 link to the frozen AA/clinical features, and 37 with at least 50 strictly annotated alpha cells enter the primary molecular model.

B, Re-derived log2 fold changes for 14,135 expressed mouse genes; highlighted points are the 13 up and 50 down frozen genes. Contrasts share the controls and are not independent experiments. This analysis does not exactly reproduce the published ScreenDMT pipeline.

C, The fixed human measurability rule retains 10 up and 36 down genes with CPM >1 in at least 20% of primary donors. No replacement genes were selected from functional associations.

D, Programme scores versus median detected RNA features in 37 donors (25 controls, 12 T2D). The displayed Spearman coefficient is a saved descriptive technical diagnostic without multiplicity adjustment. No regression was fitted for this scatter.

E, Saved partial-residual coordinates for the primary programme–AA model; the line uses the saved coefficient. β={primary.beta:.6f}, 95% CI [{primary.ci_low:.6f}, {primary.ci_high:.6f}], p={primary.p:.6f}, n=37. Inference uses OLS, HC3 covariance and Student-t reference with 28 residual degrees of freedom. Covariates are HbA1c, age, male category, BMI, isolation year, log median detected features and sequencing chemistry. AA response is the mean log(glucagon + 2) increment during AA exposure versus basal fractions.

F, Saved primary and fixed-sensitivity coefficients for the shifted-log AA outcome. Points show coefficients and whiskers 95% intervals. OLS rows use HC3/Student-t inference; Huber uses H1 covariance and normal-reference intervals. The mean-log-score row uses a different expression-score definition and its own frozen SD. The all-linked row has 38 donors; other rows have 37. Native-secretion units and secondary outcomes are excluded from this shared axis.

G, All 37 leave-one-donor-out point estimates, ordered by omitted donor identifier; each fit has 36 donors. The solid line is the full-sample estimate and the dashed line zero. Points are not confidence intervals.

H, Correlations between 50-cell subsample scores and full-cell donor scores across 37 donors, for 100 fixed-seed resamples. Each dot is one resample; boxes show medians and interquartile ranges, and whiskers the observed ranges. Horizontal jitter is for display. Genes, the 29,771-gene background, average-tie percentile ranks and original scaling remain fixed. The conditional cell-sampling ICC describes finite-cell variation in these stored cells, not biological repeatability, reliability at every donor's full cell count or independent functional validation.

The programme measures mouse-knockdown-like transcriptional resemblance. It does not measure human RNA methylation or establish causality, mediation, AA specificity or a human m6A mechanism.
'''
caption_path=FIG/(stem+'_caption.txt');caption_path.write_text(caption,encoding='utf-8')
assert all(sha(paths[name])==r['sha256'] for name,r in input_hashes.items())
manifest=dict(date='2026-12-15',status='rendered_pending_visual_review',private_pilot=True,
 figure_replaces_r4=False,models_fitted=0,panel_labels=list('ABCDEFGH'),
 primary=dict(n=int(primary.n),beta=float(primary.beta),ci_low=float(primary.ci_low),ci_high=float(primary.ci_high),
              p=float(primary.p),method=str(primary.method)),
 forest_rows=forest[['analysis','outcome','method','n','beta','ci_low','ci_high']].to_dict('records'),
 external_counts=dict(samples=emd['samples'],group_counts=emd['group_counts'],expressed_genes=len(de),
                       shared_qualified=external['shared_direction_FDR_and_effect_pass'],frozen_genes=len(signature),measurable_genes=46),
 input_files=input_hashes,outputs=[dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in [svg,png,caption_path,preview]],
 preview_panel_crops=crops,runtime=dict(python=sys.executable,python_version=sys.version,matplotlib=matplotlib.__version__,numpy=np.__version__,pandas=pd.__version__),
 code=dict(path=str(Path(__file__)),sha256=sha(Path(__file__))))
(QA/(stem+'_manifest.json')).write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(svg=str(svg),png=str(png),preview=str(preview),panels=8),indent=2))
