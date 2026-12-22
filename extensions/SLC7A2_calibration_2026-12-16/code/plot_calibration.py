"""Descriptive calibration figures; no phenotype access or inferential models."""
from pathlib import Path
import os, sys, json, hashlib, argparse
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from release_inputs import calibration_donors
sys.dont_write_bytecode = True
CAL = Path(__file__).resolve().parents[1]
TMP = CAL / 'data/tmp/plotting'
TMP.mkdir(parents=True, exist_ok=True)
os.environ['MPLCONFIGDIR'] = str(TMP)
os.environ['TMP'] = os.environ['TEMP'] = str(TMP)
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

COLORS = ['#0072B2', '#D55E00', '#009E73', '#CC79A7']
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
    'svg.fonttype': 'none', 'svg.hashsalt': 'SLC7A2-calibration-20261216',
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.titleweight': 'bold', 'axes.titlesize': 12,
    'pdf.fonttype': 42, 'savefig.facecolor': 'white'})

def clean(ax, letter, title):
    ax.text(-0.13, 1.07, letter, transform=ax.transAxes, fontsize=17, weight='bold')
    ax.set_title(title, loc='left', pad=14)

def main(output_dir=None):
    donors = calibration_donors()
    labels = {donor: f'L{i}' for i, donor in enumerate(donors, 1)}
    src = CAL / 'results/controls'
    out = Path(output_dir) if output_dir else CAL / 'figures'
    out.mkdir(parents=True,exist_ok=True)
    t = pd.read_csv(src/'constitutive_two_flank_summary_DIAGNOSTIC_ONLY.tsv', sep='\t')
    j = pd.read_csv(src/'junction_measurements.tsv', sep='\t')
    target = j[(j.event_id == 'SLC7A2_A_B_event') & (j.minimum_anchor == 12)]
    genes = pd.read_csv(CAL/'controls/selected_control_manifest.tsv', sep='\t').gene_name.tolist()
    fig, axes = plt.subplots(2, 3, figsize=(18, 11), layout='constrained')
    fig.get_layout_engine().set(w_pad=0.12, h_pad=0.13, hspace=0.10, wspace=0.08)
    ax = axes[0, 0]
    clean(ax, 'a', 'Two local observables; no full-transcript phasing')
    ax.set_xlim(-0.35, 5.4); ax.set_ylim(-1.65, 1.65); ax.axis('off')
    boxes = {'U': (0, 0), 'A': (2.1, 0.8), 'B': (2.1, -0.8), 'D': (4.2, 0)}
    for name, (x, y) in boxes.items():
        face = '#56B4E9' if name == 'A' else '#E69F00' if name == 'B' else '#D9DEE5'
        ax.add_patch(Rectangle((x, y-0.23), 0.70, 0.46, facecolor=face, edgecolor='#34495E', lw=1.2))
        ax.text(x+0.35, y, name, ha='center', va='center', weight='bold', fontsize=12)
    for a, b in [('U', 'A'), ('U', 'B'), ('A', 'D'), ('B', 'D')]:
        x1,y1=boxes[a]; x2,y2=boxes[b]
        ax.add_patch(FancyArrowPatch((x1+0.73,y1),(x2-0.03,y2),arrowstyle='->',mutation_scale=13,color='#43566D',lw=1.5))
        ax.text((x1+x2+0.7)/2,(y1+y2)/2+(0.19 if y2>=y1 else -0.22),a+b,ha='center',fontsize=10)
    ax.text(0.1, 1.43, 'Entry: UA / (UA + UB)', fontsize=11)
    ax.text(2.7, 1.43, 'Exit: AD / (AD + BD)', fontsize=11)
    ax.text(2.45, -1.50, 'Separate local junction shares\nSchematic; other annotated paths omitted', ha='center', color='#455568', fontsize=10)

    for ax, col, letter, title in [(axes[0,1], 'raw_I_over_E', 'b', 'Constitutive exons: fragment recovery'),
                                     (axes[0,2], 'start_I_over_E', 'c', 'Constitutive exons: start sensitivity')]:
        matrix = t.pivot(index='gene_name', columns='donor', values=col).reindex(index=genes, columns=donors)
        im = ax.imshow(np.log2(matrix), cmap='RdBu_r', vmin=-3.2, vmax=3.2, aspect='auto')
        clean(ax, letter, title)
        ax.set_yticks(range(len(genes)), genes, fontsize=10)
        ax.set_xticks(range(4), list(labels.values()))
        ax.set_xlabel('Library')
        for r in range(len(genes)):
            for c in range(4):
                v=float(matrix.iloc[r,c]); lv=np.log2(v)
                ax.text(c,r,f'{v:.2f}',ha='center',va='center',fontsize=9,color='white' if abs(lv)>2 else '#16212B')
        cb=fig.colorbar(im,ax=ax,fraction=0.04,pad=0.025)
        cb.set_label('log2 (ingress / egress)')
    ax=axes[1,0]
    clean(ax, 'd', 'Recovery is gene specific within libraries')
    local=[]
    for donor,color in zip(donors,COLORS):
        q=t[t.donor==donor]
        ax.scatter(q.raw_I_over_E,q.start_I_over_E,s=38,c=color,alpha=.6,edgecolors='none')
        e=target[target.donor==donor].set_index('edge')
        raw=[int(e.loc[k,'unique_QNAME_fragments']) for k in ['UA','UB','AD','BD']]
        st=[int(e.loc[k,'distinct_alignment_start_orientation']) for k in ['UA','UB','AD','BD']]
        ax.scatter(sum(raw[:2])/sum(raw[2:]),sum(st[:2])/sum(st[2:]),marker='D',s=85,c=color,edgecolors='#17232F',linewidths=.8,label=labels[donor])
        for name,ix in [('Entry',[0,1]),('Exit',[2,3])]:
            rshare=raw[ix[0]]/sum(raw[i] for i in ix)
            sshare=st[ix[0]]/sum(st[i] for i in ix)
            local.append({'donor':donor,'flank':name,'raw_share':rshare,'start_share':sshare,
                          'fragments':sum(raw[i] for i in ix),'start_signatures':sum(st[i] for i in ix)})
    ax.plot([.08,12],[.08,12],color='#8B949E',lw=1,ls='--')
    ax.axvline(1,color='#CFD5DD',lw=.8); ax.axhline(1,color='#CFD5DD',lw=.8)
    ax.set(xscale='log',yscale='log',xlim=(.08,12),ylim=(.08,12),xlabel='Fragment ingress / egress',ylabel='Start-signature ingress / egress')
    ax.legend(frameon=False,fontsize=9,title='Diamonds: SLC7A2',title_fontsize=9,loc='upper left')
    ax.text(.98,.025,'Circles: 12 fixed control exons',transform=ax.transAxes,ha='right',fontsize=9)
    local=pd.DataFrame(local)
    ax=axes[1,1]
    clean(ax, 'e', 'Local shares respond differently to start collapse')
    for donor,color in zip(donors,COLORS):
        for flank,marker in [('Entry','o'),('Exit','s')]:
            p=local[(local.donor==donor)&(local.flank==flank)].iloc[0]
            ax.scatter(p.raw_share,p.start_share,s=85,c=color,marker=marker,edgecolors='white',linewidths=.7)
            if not (flank=='Exit' and donor in (donors[0], donors[2])):
                ax.annotate(labels[donor]+(' in' if flank=='Entry' else ' out'),(p.raw_share,p.start_share),xytext=(-4,9 if flank=='Entry' else -16),textcoords='offset points',ha='right',fontsize=9,color=color)
    ax.annotate('L1 / L3 out', (1,1), xytext=(-10,-18), textcoords='offset points',
                ha='right', fontsize=9, color='#354556', arrowprops={'arrowstyle':'-', 'color':'#8B949E','lw':.7})
    ax.plot([.45,1.03],[.45,1.03],color='#8B949E',ls='--',lw=1)
    ax.set(xlim=(.45,1.035),ylim=(.45,1.045),xlabel='A-branch share of QNAME fragments',ylabel='A-branch share of edge/start signatures')
    ax.text(.03,.03,'Circle: entry    Square: exit\nStart collapse is a diagnostic, not molecule counting.',transform=ax.transAxes,fontsize=9)

    ax=axes[1,2]
    clean(ax, 'f', 'Support is lower on the exit flank')
    x=np.arange(4)
    for flank,delta,col in [('Entry',-.18,'#0072B2'),('Exit',.18,'#D55E00')]:
        q=local[local.flank==flank].set_index('donor').reindex(donors)
        ax.bar(x+delta,q.fragments,width=.34,color=col,alpha=.82,label=flank+' fragments')
        ax.scatter(x+delta,q.start_signatures,c='white',edgecolors='#17232F',marker='D',s=35,zorder=4)
        for xx,n,s in zip(x+delta,q.fragments,q.start_signatures):
            ax.text(xx,n*1.08,str(int(n)),ha='center',fontsize=9)
    ax.axhline(40,color='#717C8C',ls='--',lw=1,label='Frozen fragment floor (40)')
    ax.set(yscale='log',ylim=(3.5,600),xticks=x,xticklabels=list(labels.values()),xlabel='Library',ylabel='Fragments or edge/start signatures')
    ax.legend(loc='upper left',fontsize=9,frameon=False)
    ax.text(.02,.02,'White diamonds: edge/start signatures\nOther stability criteria apply separately.',transform=ax.transAxes,fontsize=9,bbox={'facecolor':'white','alpha':.85,'edgecolor':'none','pad':3})
    fig.suptitle('Outcome-blind calibration of SLC7A2 local junction measurements',fontsize=18,weight='bold')
    fig.supxlabel('Four donor libraries. Descriptive technical diagnostics; no AA outcomes, corrected isoform fractions or molecular confidence intervals.',fontsize=10)
    for ext in ['svg','png','pdf']:
        fig.savefig(out/f'Figure1_four_library_calibration.{ext}',dpi=250,metadata={'Date':None} if ext=='svg' else {'CreationDate':None} if ext=='pdf' else None)
    plt.close(fig)
    local.to_csv(out/'Figure1_target_source_data.tsv',sep='\t',index=False)
    provenance={'inputs':[{'path':str(p.relative_to(CAL)).replace('\\','/'),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in [src/'constitutive_two_flank_summary_DIAGNOSTIC_ONLY.tsv',src/'junction_measurements.tsv',CAL/'controls/selected_control_manifest.tsv']],
        'no_AA_or_clinical_outcomes_used':True,'panels':'a-f','start_signatures_are_not_molecules':True}
    (out/'Figure1_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print(json.dumps({'figure':'figures/Figure1_four_library_calibration.svg','panels':6,'target_source_rows':len(local)}))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path)
    main(parser.parse_args().output_dir)
