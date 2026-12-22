"""Multipanel supporting figures from the verified r4 outputs, without refitting."""
from pathlib import Path
import json

from .style import (np, pd, plt, CONTROL, T2D, GREEN, PURPLE, GRAY, INK,
                    panel, clean, forest, violin_points)

GROUPS = [('control', CONTROL, 'Control'), ('T2D', T2D, 'T2D')]
WINDOWS = [('Basal', 1, 12), ('AA', 14, 43), ('AA + G3', 45, 63),
           ('AA + G16.7', 65, 83), ('IBMX', 85, 103),
           ('Wash', 105, 123), ('KCl', 125, 140)]
HB_LABEL = 'HbA1c (mmol/mol)'
NATIVE = 'Glucagon (pg/100 islets/min)'


def _profile(ax, values, cohort, columns, legend=False):
    for group, color, label in GROUPS:
        ids = cohort.index[cohort.group.eq(group)]
        frame = values.reindex(ids)[columns]
        x = np.asarray(columns)
        ax.fill_between(x, frame.quantile(.25), frame.quantile(.75), color=color, alpha=.14, lw=0)
        ax.plot(x, frame.median(), color=color, lw=1.5, label=f'{label} (n={len(frame)})')
    if legend:
        ax.legend(frameon=False, handlelength=1.5)
    ax.set_xlabel('Collected fraction (1 minute/fraction)')
    ax.set_ylabel(NATIVE)
    clean(ax)


def _scatter_groups(ax, data, x, y, legend=False):
    for group, color, label in GROUPS:
        d = data[data.group.eq(group)].dropna(subset=[x, y])
        ax.scatter(d[x], d[y], color=color, s=13, alpha=.75, lw=.25,
                   edgecolors='white', label=f'{label} (n={len(d)})', zorder=3)
    if legend:
        ax.legend(frameon=False, handletextpad=.3)
    clean(ax)


def _heatmap(ax, array, xlabels, ylabels, cmap='Blues', vmin=0, vmax=None, fmt='d'):
    im = ax.pcolormesh(np.asarray(array), cmap=cmap, vmin=vmin, vmax=vmax,
                       shading='flat', edgecolors='none', rasterized=False)
    ax.set_xticks(np.arange(len(xlabels))+.5, xlabels)
    ax.set_yticks(np.arange(len(ylabels))+.5, ylabels)
    ax.set_ylim(len(ylabels),0)
    if np.asarray(array).size <= 49:
        high = np.nanmax(array)
        for row in range(len(ylabels)):
            for col in range(len(xlabels)):
                value = array[row, col]
                text = str(int(value)) if fmt == 'd' else format(value, fmt)
                ax.text(col+.5, row+.5, text, ha='center', va='center', fontsize=7,
                        color='white' if value > .6 * high else INK)
    ax.tick_params(length=0)
    return im


def build_s1(ctx):
    """Retained Penn protocol and observed native secretion, six panels."""
    J = ctx.J
    values = ctx.traces()
    fig, axes = plt.subplots(3, 2, figsize=(7.4, 8.8), layout='constrained')
    axes = axes.ravel()
    ax = panel(axes[0], 'a', 'Retained analytical windows')
    for i, (label, first, last) in enumerate(WINDOWS):
        color = CONTROL if label == 'AA' else GRAY
        ax.barh(i, last-first+1, left=first, color=color, alpha=.9 if label=='AA' else .45, height=.55)
        ax.text((first+last)/2, i, f'{first}–{last}', ha='center', va='center', fontsize=6.5)
    ax.set_yticks(range(7), [row[0] for row in WINDOWS])
    ax.invert_yaxis()
    ax.set(xlim=(0, 142), xlabel='Collected fraction (1 minute/fraction)')

    ax = panel(axes[1], 'b', 'Sequential glucagon secretion')
    _profile(ax, values, J, list(range(1, 141)), legend=True)
    ax.axvspan(14, 43, color=CONTROL, alpha=.045, zorder=0)

    ax = panel(axes[2], 'c', 'Retained amino acid interval')
    _profile(ax, values, J, list(range(14, 44)))
    ax.set_xlim(14, 43)

    ax = panel(axes[3], 'd', 'Individual AA response profiles')
    ids = J.sort_values('hba1c').index
    raw = values.reindex(ids)
    matrix = np.log(raw[list(range(14,44))]+2).sub(np.log(raw[list(range(1,13))]+2).mean(axis=1), axis=0)
    limit = max(abs(np.quantile(matrix.to_numpy(), [.01, .99])))
    image = ax.pcolormesh(np.arange(13.5,44,1),np.arange(.5,len(ids)+1.5,1),matrix,
                         cmap='RdBu_r',vmin=-limit,vmax=limit,shading='flat',
                         edgecolors='none',rasterized=False)
    ax.set_ylim(len(ids)+.5,.5)
    ax.set(xlabel='Collected AA fraction', ylabel='Donor rank by increasing HbA1c')
    bar = fig.colorbar(image, ax=ax, fraction=.05, pad=.025)
    if bar.solids is not None: bar.solids.set_rasterized(False)
    bar.set_label('Log(glucagon + 2) minus basal mean', fontsize=6.7)
    bar.ax.tick_params(labelsize=6.2)

    ax = panel(axes[4], 'e', 'Observed basal and AA output')
    arrays, labels, colors = [], [], []
    for group, color, label in GROUPS:
        data = J[J.group.eq(group)]
        for feature, name in [('raw_basal','Basal'), ('raw_AA','AA')]:
            arrays.append(data[feature]); labels.append(label+'\n'+name); colors.append(color)
    violin_points(ax, arrays, labels, colors)
    ax.set_ylabel('Window mean (pg/100 islets/min)')
    all_values=np.concatenate([np.asarray(a,float) for a in arrays])
    assert np.nanmin(all_values)>0
    ax.set_yscale('log')
    ax.set_ylim(np.nanmin(all_values)*.75,np.nanmax(all_values)*1.25)

    ax = panel(axes[5], 'f', 'Deposited missing observations')
    long = ctx.read(ctx.source/'code/data/processed/perifusion_long.tsv.gz')
    frame = long[(long.lab=='Penn') & (long.hormone=='glucagon')]
    raw = frame.pivot(index='donor', columns='fraction', values='value').reindex(J.index)
    counts, rates = [], []
    for _, first, last in WINDOWS:
        data = raw[list(range(first,last+1))]
        counts.append(int(data.isna().sum().sum()))
        rates.append(100 * counts[-1]/data.size)
    x = np.arange(len(WINDOWS))
    ax.bar(x, rates, color=GRAY, width=.65, alpha=.75)
    for position, rate, count in zip(x, rates, counts):
        ax.annotate(str(count), (position, rate), xytext=(0,3), textcoords='offset points', ha='center', fontsize=6.5)
    ax.set_xticks(x, ['Basal','AA','G3','G16.7','IBMX','Wash','KCl'], rotation=40, ha='right')
    ax.set_ylabel('Values missing before interpolation (%)')
    ax.set_ylim(0, max(rates)*1.35+.02)
    ctx.save(fig, 'SupplementFigure1', panel_sources={
        'a': 'Frozen Penn analytical windows, not authenticated physical collection delay',
        'b,c,d,f': 'source/code/data/processed/perifusion_long.tsv.gz; frozen primary112',
        'e': 'retained_analyses/evidence/donor_features_and_manifest.tsv'})


def build_s2(ctx):
    """Matched insulin/glucagon contrasts and conditional sensitivities, eight panels."""
    H = ctx.table('hormone_release_donors.tsv')
    table = ctx.table('T09_matched_hormone_models.tsv')
    fig, axes = plt.subplots(4, 2, figsize=(7.4, 9.4), layout='constrained')
    axes = axes.ravel()
    for i, (x,y,title) in enumerate([
        ('ins_AA','log_aa_increment','Full AA contrasts'),
        ('ins_early','log_early_increment','Early AA contrasts'),
        ('ins_glucose','gcg_glucose','Glucose change with AA present'),
        ('ins_KCl','gcg_KCl','KCl versus preceding wash')]):
        ax = panel(axes[i], chr(97+i), title)
        _scatter_groups(ax, H, x, y, legend=i==0)
        ax.axhline(0, color=GRAY, lw=.6, ls=':')
        ax.axvline(0, color=GRAY, lw=.6, ls=':')
        ax.set_xlabel('Insulin shifted-log contrast')
        ax.set_ylabel('Glucagon shifted-log contrast')
    ax = panel(axes[4], 'e', 'Clinical adjustment in the matched sample')
    rows, labels, colors = [], [], []
    for endpoint, name, color in [('log_aa_increment','Full AA',CONTROL),('log_early_increment','Early AA',T2D)]:
        for analysis, short in [('demographics','Demographics'),('plus HbA1c','+ HbA1c')]:
            rows.append(table[(table.hormone_endpoint==endpoint)&(table['sample']=='all')&(table.analysis==analysis)])
            labels.append(name+' / '+short); colors.append(color)
    forest(ax, pd.concat(rows), labels, 'Glucagon contrast per insulin-contrast SD', colors=colors)

    ax = panel(axes[5], 'f', 'Complete-case subset sensitivities')
    rows, labels, colors = [], [], []
    for sample, short in [('all','All matched'),('composition','Composition'),('content','Content')]:
        for endpoint, name, color in [('log_aa_increment','AA',CONTROL),('log_early_increment','Early',T2D)]:
            d = table[(table.hormone_endpoint==endpoint)&(table['sample']==sample)&(table.analysis=='plus HbA1c')]
            rows.append(d); labels.append(f'{short}, {name} (n={int(d.iloc[0].n)})'); colors.append(color)
    forest(ax, pd.concat(rows), labels, 'Glucagon contrast per insulin-contrast SD', colors=colors)

    ax = panel(axes[6], 'g', 'Symmetric inferred-flag substitutions')
    d = ctx.table('T09_hormone_floor_sensitivity.tsv').sort_values('flag_multiplier')
    forest(ax, d, ['Zero flagged values','Half flagged values','Retain deposited values'],
           'AA glucagon contrast per insulin-contrast SD')

    ax = panel(axes[7], 'h', 'Formal quality-by-insulin interactions')
    d = ctx.table('T09_quality_interactions.tsv')
    quality = {'viability':'Viability','cold_ischemia_h':'Cold ischaemia','alpha_frac_hist':'Alpha fraction'}
    labels = [('AA' if r.hormone_endpoint=='log_aa_increment' else 'Early')+' / '+quality[r.quality] for r in d.itertuples()]
    colors = [CONTROL if row.hormone_endpoint=='log_aa_increment' else T2D for row in d.itertuples()]
    forest(ax, d, labels, 'Change per insulin SD × quality SD', colors=colors)
    ctx.save(fig, 'SupplementFigure2', panel_sources={
        'a,b,c,d': 'retained_analyses/tables/hormone_release_donors.tsv (110 matched donors)',
        'e,f': 'retained_analyses/tables/T09_matched_hormone_models.tsv',
        'g': 'retained_analyses/tables/T09_hormone_floor_sensitivity.tsv',
        'h': 'retained_analyses/tables/T09_quality_interactions.tsv'})


def _flag_bars(ax, data, denominator, numerator, strata, labels, colors):
    windows = ['basal','first3_retained_AA','AA']
    width = .75/len(strata)
    for i, (stratum,label,color) in enumerate(zip(strata,labels,colors)):
        d = data[data.stratum.eq(stratum)].set_index('window').loc[windows]
        rate = 100*d[numerator]/d[denominator]
        ax.bar(np.arange(3)+(i-(len(strata)-1)/2)*width, rate, width=width*.9, color=color, label=label)
    ax.set_xticks(range(3), ['Basal','First 3 AA','Full AA'])
    ax.set_ylabel('With inferred flags (%)')
    ax.legend(frameon=False, ncol=1, handlelength=1.1)


def build_s3(ctx):
    """Inferred flags and fixed transformation sensitivities, six panels."""
    flags = ctx.table('T03_censor_prevalence.tsv')
    sensitivity = ctx.table('T03_offset_baseline_floor_sensitivities.tsv')
    fig, axes = plt.subplots(3, 2, figsize=(7.4, 8.5), layout='constrained')
    axes = axes.ravel()
    ax = panel(axes[0], 'a', 'Donors with any inferred flag')
    _flag_bars(ax, flags[flags.stratification.eq('diagnosis')], 'n_donors', 'donors_flagged',
               ['control','T2D'], ['Control (n=69)','T2D (n=43)'], [CONTROL,T2D])
    ax = panel(axes[1], 'b', 'Flagged collected fractions')
    _flag_bars(ax, flags[flags.stratification.eq('diagnosis')], 'n_fractions', 'fractions_flagged',
               ['control','T2D'], ['Control','T2D'], [CONTROL,T2D])
    ax = panel(axes[2], 'c', 'Donor flags across HbA1c tertiles')
    _flag_bars(ax, flags[flags.stratification.eq('HbA1c tertile')], 'n_donors', 'donors_flagged',
               ['lower','middle','upper'], ['Lower (n=42)','Middle (n=32)','Upper (n=38)'], [CONTROL,GREEN,T2D])
    ax = panel(axes[3], 'd', 'Fixed offset and basal-window choices')
    d = sensitivity[sensitivity.analysis.eq('fixed offset/basal sensitivity')]
    for baseline, color, short in [('basal1-12',CONTROL,'Basal 1–12'),('basal8-12',T2D,'Basal 8–12')]:
        q = d[d.baseline.eq(baseline)].sort_values('offset')
        ax.fill_between(q.offset, q.ci_low, q.ci_high, color=color, alpha=.10, lw=0)
        ax.plot(q.offset, q.beta, 'o-', color=color, ms=3.5, label=short)
    ax.axhline(0, color=GRAY, lw=.8, ls='--')
    ax.set(xscale='log', xlabel='Fixed glucagon log offset', ylabel='AA slope per 10 mmol/mol HbA1c')
    ax.set_xticks([.5,1,2,4,8], ['0.5','1','2','4','8'])
    ax.legend(frameon=False)
    for ax, letter, rule, title in [(axes[4],'e','stored','Stored inferred-flag substitutions'),
                                   (axes[5],'f','deterministic_smallest_mode','Deterministic mode-rule substitutions')]:
        panel(ax,letter,title)
        d = sensitivity[sensitivity.floor_rule.eq(rule)].sort_values('flag_multiplier')
        forest(ax,d,['Zero flagged values','Half flagged values','Retain values'],
               'AA slope per 10 mmol/mol HbA1c')
    ctx.save(fig,'SupplementFigure3',panel_sources={
        'a,b,c':'retained_analyses/tables/T03_censor_prevalence.tsv',
        'd,e,f':'retained_analyses/tables/T03_offset_baseline_floor_sensitivities.tsv; inferred flags are not authenticated laboratory LOQs'})


def build_s4(ctx):
    """Matched multimodal measurements; whole-islet endpoints retain panels a-f."""
    estimates = ctx.table('T08_whole_islet_modalities_AA.tsv')
    overlap = ctx.table('T05_modality_donor_overlap.tsv')
    fig, axes = plt.subplots(3,3,figsize=(7.4,9.6),layout='constrained')
    axes=axes.ravel()
    ax=panel(axes[0],'a','Matched modality coverage')
    modalities=['Penn_primary','oxygen','calcium','sorted_alpha','single_cell_alpha']
    n_all=[int(overlap[(overlap.modality1==m)&(overlap.modality2==m)].iloc[0].n_shared) for m in modalities]
    n_t2d=[int(overlap[(overlap.modality1==m)&(overlap.modality2=='Penn_T2D')].iloc[0].n_shared) for m in modalities]
    ax.bar(range(len(modalities)),np.array(n_all)-np.array(n_t2d),color=CONTROL,label='Control')
    ax.bar(range(len(modalities)),n_t2d,bottom=np.array(n_all)-np.array(n_t2d),color=T2D,label='T2D')
    for x,n in enumerate(n_all):ax.text(x,n+1,f'n={n}',ha='center',fontsize=7)
    ax.set(xticks=range(5),ylabel='Donors',ylim=(0,135))
    ax.set_xticklabels(['Primary','Oxygen','Calcium','Sorted RNA','Single-cell'],rotation=45,ha='right')
    ax.legend(frameon=False,ncol=2,loc='upper center')
    ax=panel(axes[1],'b','Donor overlap')
    names=modalities;labels=['Primary','Oxygen','Calcium','RNA','scRNA']
    matrix=overlap.pivot(index='modality1',columns='modality2',values='n_shared').loc[names,names].to_numpy()
    _heatmap(ax,matrix,labels,labels,vmax=112)
    ax.tick_params(axis='x',labelrotation=40)
    for ax, letter, modality, title in [(axes[2],'c','oxygen','Oxygen associations'),
                                        (axes[3],'d','calcium','Calcium associations')]:
        panel(ax,letter,title)
        d=estimates[estimates.modality.eq(modality)]
        names={'basal':'Basal','aam_response':'AA response','glucose_3_response':'G3 response',
               'glucose_16_response':'G16.7 response','spare_capacity':'Spare capacity','maximal':'Maximal',
               'aam_minus_basal':'AA minus basal','low_minus_aam':'G3 minus AA',
               'high_minus_low':'G16.7 minus G3','kcl_minus_high':'KCl minus G16.7'}
        short_names={'basal':'Basal','aam_response':'AA','glucose_3_response':'G3',
                     'glucose_16_response':'G16.7','spare_capacity':'Spare','maximal':'Maximal',
                     'aam_minus_basal':'AA − basal','low_minus_aam':'G3 − AA',
                     'high_minus_low':'G16.7 − G3','kcl_minus_high':'KCl − G16.7'}
        labels=[short_names[r.feature]+f' ({int(r.n)})' for r in d.itertuples()]
        forest(ax,d,labels,'AA response SD per\nfeature SD',colors=CONTROL if modality=='oxygen' else PURPLE)
    for ax, letter, modality, feature, filename, title in [
        (axes[4],'e','oxygen','basal','results/tables/oxygen_features.tsv','Basal oxygen versus AA'),
        (axes[5],'f','calcium','aam_minus_basal','results/tables/extension/calcium_features.tsv','Calcium versus AA')]:
        panel(ax,letter,title)
        source=ctx.read(ctx.source/filename).set_index('donor')
        if modality=='oxygen' and 'usable' in source:source=source[source.usable.astype(bool)]
        d=ctx.J[['group','log_aa_increment','hba1c','age','male','bmi','isolation_year']].join(source[[feature]],how='inner').dropna()
        d['feature_z']=(d[feature]-d[feature].mean())/d[feature].std(ddof=1)
        d['response_z']=(d.log_aa_increment-d.log_aa_increment.mean())/d.log_aa_increment.std(ddof=1)
        _scatter_groups(ax,d,'feature_z','response_z',legend=letter=='e')
        ax.set(xlabel=('Basal oxygen' if modality=='oxygen' else 'Calcium AA minus basal')+' (SD)',ylabel='Observed AA response (SD)')
    ax=panel(axes[6],'g','Sorted-alpha gene effects')
    genes=ctx.table('T07_sorted_alpha_expression_corrected.tsv')
    genes=genes[genes.phenotype.eq('log_aa_increment')].sort_values('gene').reset_index(drop=True)
    assert len(genes)==36 and genes.gene.is_unique
    coefficient=genes.beta.to_numpy().reshape(12,3)
    color_limit=float(np.max(abs(coefficient)))
    image=ax.pcolormesh(coefficient,cmap='RdBu_r',vmin=-color_limit,vmax=color_limit,
                        shading='flat',edgecolors='none',rasterized=False)
    ax.set_ylim(12,0)
    for i,row in genes.iterrows():
        ax.text(i%3+.5,i//3+.5,row.gene,ha='center',va='center',fontsize=7.0,
                color='white' if abs(row.beta)>.62*color_limit else INK)
    ax.set_xticks([]);ax.set_yticks([])
    colorbar=fig.colorbar(image,ax=ax,orientation='horizontal',fraction=.05,pad=.035)
    if colorbar.solids is not None: colorbar.solids.set_rasterized(False)
    colorbar.set_label('AA SD per expression SD\nMinimum BH q = 0.930',fontsize=6.3)
    colorbar.ax.tick_params(labelsize=6)
    ax=panel(axes[7],'h','Four-gene programme')
    molecular=ctx.ev('external_state_associations.tsv')
    analyses=[('annotated_alpha primary clinical + HbA1c','Clinical (38)'),
              ('annotated_alpha + RNA quality','RNA quality (38)'),
              ('annotated_alpha + RNA detected-feature count sensitivity','Features (38)'),
              ('annotated_alpha + chemistry','Chemistry (38)'),
              ('annotated_alpha n_alpha >=50','≥50 cells (37)')]
    selected=[]
    for analysis,label in analyses:
        d=molecular[(molecular.analysis.eq(analysis))&(molecular.outcome.eq('log_aa_increment'))].copy()
        assert len(d)==1
        for column in ['beta','ci_low','ci_high']:
            d[column]=d[column]/d.outcome_sd
        selected.append(d)
    forest(ax,pd.concat(selected),[label for _,label in analyses],
           'AA response SD per\nprogramme SD',colors=GREEN)
    ax=panel(axes[8],'i','Programme versus AA')
    data=ctx.ev('molecular_donor_features_annotated_alpha.tsv').copy()
    assert len(data)==38
    data['response_z']=(data.log_aa_increment-data.log_aa_increment.mean())/data.log_aa_increment.std(ddof=1)
    _scatter_groups(ax,data,'state_score','response_z',legend=True)
    ax.set(xlabel='Fixed programme score (SD)',ylabel='Observed AA response (SD)')
    ctx.save(fig,'SupplementFigure4',panel_sources={
        'a,b':'retained_analyses/tables/T05_modality_donor_overlap.tsv',
        'c,d':'retained_analyses/tables/T08_whole_islet_modalities_AA.tsv',
        'e':'source/results/tables/oxygen_features.tsv; matched primary cohort',
        'f':'source/results/tables/extension/calcium_features.tsv; matched primary cohort',
        'g':'retained_analyses/tables/T07_sorted_alpha_expression_corrected.tsv; all36AAgenes,minBHq.930,no gene discoveries',
        'h':'retained_analyses/evidence/external_state_associations.tsv; predeclaredfourgenescore,plot-onlyoutcomeSDconversion',
        'i':'retained_analyses/evidence/molecular_donor_features_annotated_alpha.tsv; descriptive38donors'})


def build_s5(ctx):
    """Related HumanIslets exocytosis endpoint, with uncertainty and cohort overlap."""

    primary=pd.read_csv(ctx.results/'analysis/humanislets/primary_donor_data.csv',
                        keep_default_na=False,na_values=['NA',''])
    assert primary.diagnosis.eq('None').sum()==65 and primary.diagnosis.eq('Type2').sum()==12
    models=ctx.ext('primary_and_sensitivity_models.tsv')
    secondary=ctx.ext('secondary_models.tsv')
    summary=json.loads((ctx.results/'analysis/humanislets/results.json').read_text())
    estimate=summary['primary']
    fig,axes=plt.subplots(3,3,figsize=(7.4,9.0),layout='constrained')
    axes=axes.ravel()
    ax=panel(axes[0],'a','Primary analysis eligibility')
    flow=ctx.ext('cohort_flow.tsv').iloc[2:]
    ax.bar(range(len(flow)),flow.unique_donors,color=[GRAY]*(len(flow)-1)+[CONTROL],alpha=.8)
    for i,n in enumerate(flow.unique_donors):ax.text(i,n+1,str(n),ha='center',fontsize=6.5)
    ax.set_xticks(range(len(flow)),['5 mM','Adult','No T1D','Exocytosis','HbA1c','All cov.'],rotation=50,ha='right')
    ax.set(ylabel='Donors',ylim=(0,112))
    ax=panel(axes[1],'b','Observed donor exocytosis')
    for group,color,label in [('None',CONTROL,'No diabetes'),('Type2',T2D,'T2D')]:
        d=primary[primary.diagnosis.eq(group)]
        ax.scatter((d.hba1c-2.15)*10.929,d.total_exocytosis_fF_pF_donor,s=13,color=color,alpha=.8,lw=.25,edgecolors='white',label=f'{label} (n={len(d)})')
    ax.set(xlabel=HB_LABEL,ylabel='Alpha exocytosis (fF/pF)')
    ax.legend(frameon=False,handletextpad=.2,fontsize=6.2)
    ax=panel(axes[2],'c','Primary outcome distribution')
    arrays=[primary.loc[primary.diagnosis.eq(g),'total_exocytosis_fF_pF_donor'] for g in ['None','Type2']]
    violin_points(ax,arrays,['No diabetes\n(n=65)','T2D\n(n=12)'],[CONTROL,T2D])
    ax.set_ylabel('Alpha exocytosis (fF/pF)')
    ax=panel(axes[3],'d','Native-scale robustness checks')
    d=models.iloc[:2].copy()
    boot=pd.DataFrame([dict(beta=estimate['beta'],ci_low=summary['bootstrap']['ci_low'],ci_high=summary['bootstrap']['ci_high'])])
    d=pd.concat([d,boot],ignore_index=True)
    forest(ax,d,['Primary HC3','Huber H1','Donor bootstrap'], 'fF/pF per 10 mmol/mol\nHbA1c',colors=[CONTROL,PURPLE,GRAY])
    ax=panel(axes[4],'e','Donor-bootstrap slope distribution')
    draws=ctx.ext('primary_donor_bootstrap.tsv')
    ax.hist(draws.beta,bins=35,color=CONTROL,alpha=.65,edgecolor='white',linewidth=.25)
    ax.axvline(0,color=GRAY,ls='--',lw=.8)
    ax.axvline(estimate['beta'],color=INK,lw=1)
    ax.set(xlabel='Native slope per 10 mmol/mol\nHbA1c',ylabel='Bootstrap draws')
    ax=panel(axes[5],'f','Single-donor omission')
    loo=ctx.ext('leave_one_donor_out.tsv').sort_values('beta')
    ax.plot(range(1,len(loo)+1),loo.beta,color=CONTROL,lw=1.3)
    ax.axhline(estimate['beta'],color=INK,ls='--',lw=.8,label='Full sample')
    ax.set(xlabel='Excluded donor (ranked)',ylabel='Native slope per 10 mmol/mol\nHbA1c')
    ax.legend(frameon=False,fontsize=6.5)
    ax=panel(axes[6],'g','Glucose-condition estimates')
    d=pd.concat([secondary.iloc[[0]],models.iloc[[0]],secondary.iloc[[1,2]]])
    forest(ax,d,['1 mM (n=33)','5 mM primary (n=77)','10 mM (n=32)','Pooled (n=82)'],
           'fF/pF per 10 mmol/mol\nHbA1c',colors=[GRAY,CONTROL,GRAY,GRAY])
    ax=panel(axes[7],'h','Donor overlap across conditions')
    alpha=ctx.ext('all_alpha_eligible_condition_rows.csv')
    sets={g:set(alpha.loc[alpha.glucose_mM.eq(g),'record_id']) for g in [1,5,10]}
    matrix=np.array([[len(sets[a]&sets[b]) for b in [1,5,10]] for a in [1,5,10]])
    _heatmap(ax,matrix,['1 mM','5 mM','10 mM'],['1 mM','5 mM','10 mM'],vmax=77)
    ax=panel(axes[8],'i','Matched cell-type comparison')
    matched=ctx.ext('matched_cell_type_slopes.tsv')
    interaction=secondary[secondary.test_id.eq('alpha_beta_interaction')]
    d=pd.concat([matched,interaction],ignore_index=True)
    forest(ax,d,['Alpha slope','Beta slope','Alpha − beta'], 'fF/pF per 10 mmol/mol\nHbA1c',colors=[CONTROL,PURPLE,GRAY])
    ax.text(.03,.03,'74 matched donors',transform=ax.transAxes,fontsize=6.3)
    ctx.save(fig,'SupplementFigure5',panel_sources={
        'a':'analysis/humanislets/cohort_flow.tsv',
        'b,c':'analysis/humanislets/primary_donor_data.csv; 77 donors, eight zeros retained',
        'd':'analysis/humanislets/primary_and_sensitivity_models.tsv; results.json bootstrap intervals',
        'e':'analysis/humanislets/primary_donor_bootstrap.tsv (5,000 draws)',
        'f':'analysis/humanislets/leave_one_donor_out.tsv (coefficients, not confidence intervals)',
        'g':'analysis/humanislets/secondary_models.tsv; different donor sets, not glucose interaction',
        'h':'analysis/humanislets/all_alpha_eligible_condition_rows.csv',
        'i':'analysis/humanislets/matched_cell_type_slopes.tsv; secondary_models.tsv formal interaction',
        'scope':'Depolarisation-evoked exocytosis is a related endpoint, not AA-challenge replication'})


def build(ctx):
    build_s1(ctx)
    build_s2(ctx)
    build_s3(ctx)
    build_s4(ctx)
    build_s5(ctx)
    build_graphical_abstract(ctx)


def build_graphical_abstract(ctx):
    """Compact, data-based overview; separate primary and related endpoint scales."""
    fig,axes=plt.subplots(1,3,figsize=(7.4,3.25),layout='constrained')
    ax=panel(axes[0],'a','Observed amino acid response')
    _profile(ax,ctx.traces(),ctx.J,list(range(14,44)),legend=False)
    ax.legend(frameon=False,fontsize=6.4,loc='upper right')
    ax.set_xlabel('Retained AA fraction')
    ax.set_ylabel('Glucagon (pg/100 islets/min)')
    ax=panel(axes[1],'b','Primary HbA1c associations')
    t=ctx.table('T02_primary_and_matched_sensitivities.tsv')
    d=pd.concat([t[(t.analysis.eq(label))&(t.outcome.eq('log_aa_increment'))] for label in ['all','T2D']])
    forest(ax,d,['All (n=112)','T2D (n=43)'],'Shifted-log AA slope per\n10 mmol/mol HbA1c',colors=[CONTROL,T2D])
    ax=panel(axes[2],'c','Related external endpoint')
    t=ctx.ext('primary_and_sensitivity_models.tsv').iloc[[0]]
    forest(ax,t,['5 mM glucose\n(n=77)'],'Alpha exocytosis (fF/pF) per\n10 mmol/mol HbA1c')
    ax.text(.03,.04,'Primary interval includes zero\nDifferent stimulus and readout',transform=ax.transAxes,fontsize=6.6,ha='left',va='bottom')
    ctx.save(fig,'Graphical_abstract_MolMetab_r4_FINAL',panel_sources={
        'a':'source/code/data/processed/perifusion_long.tsv.gz; frozen112primarydonors',
        'b':'retained_analyses/tables/T02_primary_and_matched_sensitivities.tsv',
        'c':'analysis/humanislets/primary_and_sensitivity_models.tsv; endpointnotAAsecretion'})
