"""Observed AA phenotype and clinical associations; descriptive displays plus stored HC3 fits."""
from .style import *


def build(ctx):
    J=ctx.J
    traces=ctx.traces()
    estimates=ctx.table('T02_primary_and_matched_sensitivities.tsv')
    fig,axes=plt.subplots(3,3,figsize=(7.4,8.3),layout='constrained')
    a=axes.ravel()
    panel(a[0],'a','Retained response windows')
    windows=[('Basal',1,12),('AA',14,43),('AA + G3',45,63),('AA + G16.7',65,83),('IBMX',85,103),('Wash',105,123),('KCl',125,140)]
    for i,(name,start,end) in enumerate(windows):
        a[0].barh(i,end-start+1,left=start,height=.58,color=CONTROL if name=='AA' else '#CED9DF')
    a[0].set_yticks(range(7),[item[0] for item in windows])
    a[0].set_ylim(6.6,-.6)
    a[0].set_xlim(0,142)
    a[0].set_xticks([1,43,83,140])
    a[0].set_xlabel('Fraction (1 minute/fraction)')
    panel(a[1],'b','Sequential glucagon release')
    for group,label,color in [('control','Control',CONTROL),('T2D','T2D',T2D)]:
        values=traces.loc[J.index[J.group.eq(group)]]
        a[1].plot(values.columns,values.median(),color=color,label=f'{label}, n={len(values)}')
        a[1].fill_between(values.columns,values.quantile(.25),values.quantile(.75),color=color,alpha=.15,lw=0)
    a[1].axvspan(14,43,color=CONTROL,alpha=.055,zorder=0)
    a[1].set(xlabel='Fraction',ylabel='Glucagon\n(pg/100 islets/min)',xlim=(1,140))
    a[1].legend(frameon=False,loc='upper left',handlelength=1.3)
    panel(a[2],'c','HbA1c exposure range')
    arrays=[(J.loc[J.group.eq(group),'hba1c']-2.15)*10.929 for group in ['control','T2D']]
    violin_points(a[2],arrays,['Control\nn=69','T2D\nn=43'],[CONTROL,T2D])
    a[2].set_ylabel('HbA1c (mmol/mol)')
    for axis,letter,column,title,label in [(a[3],'d','log_aa_increment','Observed shifted-log AA response','AA minus basal\nmean ln(glucagon + 2)'),
                                            (a[4],'e','raw_aa_increment','Observed native AA response','AA minus basal glucagon\n(pg/100 islets/min)')]:
        panel(axis,letter,title)
        for group,color in [('control',CONTROL),('T2D',T2D)]:
            subset=J[J.group.eq(group)]
            axis.scatter((subset.hba1c-2.15)*10.929,subset[column],color=color,s=11,
                         alpha=.8,edgecolors='white',linewidths=.35)
        axis.set(xlabel='HbA1c (mmol/mol)',ylabel=label)
        axis.axhline(0,lw=.6,color=GRAY,alpha=.8)
    rows=[('all','All donors\nn=112'),('T2D','T2D\nn=43')]
    for axis,letter,column,title,xlabel in [
        (a[5],'f','log_aa_increment','Adjusted shifted-log association','Shifted-log AA increment\nper 10 mmol/mol HbA1c'),
        (a[6],'g','raw_aa_increment','Adjusted native association','Glucagon increment (pg/100 islets/min)\nper 10 mmol/mol HbA1c'),
        (a[7],'h','canonical_aa','Archived GLS estimand','Archived GLS AA coefficient\nper 10 mmol/mol HbA1c')]:
        panel(axis,letter,title)
        data=pd.concat([estimates[(estimates.analysis.eq(group)) & estimates.outcome.eq(column)] for group,_ in rows])
        if len(data)!=2:
            raise ValueError('Primary clinical estimate selection failed')
        forest(axis,data,[label for _,label in rows],xlabel,[CONTROL,T2D])
    panel(a[8],'i','Observed phenotype distribution')
    violin_points(a[8],[J.loc[J.group.eq(group),'log_aa_increment'] for group in ['control','T2D']],
                  ['Control\nn=69','T2D\nn=43'],[CONTROL,T2D])
    a[8].axhline(0,lw=.6,color=GRAY)
    a[8].set_ylabel('AA minus basal\nmean ln(glucagon + 2)')
    ctx.save(fig,'Figure2',panel_sources={
        'a':'Fixed analytical windows; nominal sequence, not authenticated collection onset.',
        'b':'source/code/data/processed/perifusion_long.tsv.gz; median and interquartile range.',
        'c,d,e,i':'retained_analyses/evidence/donor_features_and_manifest.tsv; primary_eligible only.',
        'f,g,h':'retained_analyses/tables/T02_primary_and_matched_sensitivities.tsv; HC3 95% intervals; all and T2D.',
        'interpretation':'Descriptive points/distributions; archived GLS is a distinct estimand. No group-comparison p-values added.'})
