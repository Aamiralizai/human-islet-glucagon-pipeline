"""Plot the frozen-rule cohort QC audit, without outcomes or clinical labels."""
from pathlib import Path
import os, sys, json, hashlib, argparse
sys.dont_write_bytecode=True
CAL=Path(__file__).resolve().parents[1]
OUT=CAL/'figures'
TMP=CAL/'data/tmp/cohort_plotting';TMP.mkdir(parents=True,exist_ok=True)
os.environ.update(TMP=str(TMP),TEMP=str(TMP),MPLCONFIGDIR=str(TMP))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from calibration_release import final_futility
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none',
    'svg.hashsalt':'SLC7A2-cohort-20261216','axes.spines.top':False,'axes.spines.right':False,
    'axes.titlesize':12,'axes.titleweight':'bold','pdf.fonttype':42})
PASS='#009E73';FAIL='#D55E00';MISSING='#CED4DC'
CRITERIA=[('read_floor_pass','Fragments >=40'),('start_floor_pass','Starts >=10'),
    ('dominant_start_pass','Largest cluster <=25%'),('raw_start_stability_pass','Raw/start shift <=0.10'),
    ('anchor_stability_pass','Anchor shift <=0.05'),('leave_one_start_pass','Deletion shift <=0.10')]

def boolean(s):
    return s.astype(str).str.lower().eq('true')

def label(ax,letter,title):
    ax.text(-.12,1.07,letter,transform=ax.transAxes,fontsize=17,weight='bold')
    ax.set_title(title,loc='left',pad=14)

def save(fig,name):
    out=OUT;out.mkdir(parents=True,exist_ok=True)
    for ext in ['svg','png','pdf']:
        fig.savefig(out/f'{name}.{ext}',dpi=250,metadata={'Date':None} if ext=='svg' else {'CreationDate':None} if ext=='pdf' else None)
    plt.close(fig)

def main(output_dir=None):
    global OUT
    OUT=Path(output_dir) if output_dir else CAL/'figures'
    OUT.mkdir(parents=True,exist_ok=True)
    base=CAL/'independent_qc'
    fp=base/'cohort_flank_gate_components.tsv'
    dp=base/'cohort_donor_gate_summary.tsv'
    f=pd.read_csv(fp,sep='\t')
    d=pd.read_csv(dp,sep='\t')
    sources=pd.read_csv(CAL/'plans/COHORT_MEASUREMENT_SOURCES40.tsv',sep='\t')
    donors=sources.donor.tolist()
    proof=final_futility()
    if proof is None:raise RuntimeError('Missing independently certified final futility proof')
    cert=proof['certificate'];complete_ids=set(cert['complete_donorIDs'])
    assert len(donors)==cert['candidate_count'] and complete_ids.issubset(set(donors))


    measured=f[f.total_reads.notna()].copy()
    completed_measured=measured[measured.donor.isin(complete_ids)].copy()
    assert len(completed_measured)==2*cert['evaluated_complete_donors']
    completed=d[d.donor.isin(complete_ids)].copy()
    both=completed.donor[boolean(completed.both_target_flanks_pass)].tolist()
    controls=completed.donor[boolean(completed.control_panel_pass)].tolist()
    joint=sorted(set(both)&set(controls))
    assert len(joint)==cert['confirmed_passes']
    fig,axes=plt.subplots(2,3,figsize=(18,11),layout='constrained')
    fig.get_layout_engine().set(w_pad=.12,h_pad=.13,hspace=.10,wspace=.08)
    ax=axes[0,0];label(ax,'a','Certified feasibility bound')
    names=['Frozen candidates','Complete profiles','Confirmed technical passes','Optimistic maximum passes']
    nums=[len(donors),cert['evaluated_complete_donors'],cert['confirmed_passes'],cert['max_possible_joint_passes']]
    bars=ax.barh(range(4),nums,color=['#A3B3C7','#0072B2',PASS,'#B6A0C9'],height=.64)
    ax.set_yticks(range(4),names);ax.set_ylim(5.5,-.7);ax.set_xlim(0,len(donors)+7)
    ax.set_xlabel('Independent donor preparations')
    for bar,n in zip(bars,nums):ax.text(n+.6,bar.get_y()+bar.get_height()/2,str(n),va='center',weight='bold')
    ax.axvline(cert['min_required'],color='#66788D',ls='--',lw=1)
    ax.text(cert['min_required']-.5,4.0,'Frozen minimum: '+str(cert['min_required']),ha='right',fontsize=9,color='#566579')
    ax.text(.03,.04,f"{cert['confirmed_failures']} confirmed target failures; {cert['unknown_count']} unknown.\nMaximum assumes every unknown candidate passes.\nTechnical passes are not association eligibility.",transform=ax.transAxes,fontsize=9)
    for flank,ax,letter in [('ingress',axes[0,1],'b'),('egress',axes[0,2],'c')]:
        q=completed_measured[completed_measured.flank.eq(flank)]
        ok=boolean(q.all_pass)
        label(ax,letter,('Entry' if flank=='ingress' else 'Exit')+': fragment support and start diversity')
        for mask,color,name in [(~ok,FAIL,'Fails a flank guardrail'),(ok,PASS,'Passes all flank guardrails')]:
            ax.scatter(q.loc[mask,'total_reads'],q.loc[mask,'summed_starts'],s=48,c=color,alpha=.85,edgecolors='white',linewidths=.6,label=name)
        ax.axvline(40,color='#7C8795',ls='--',lw=1);ax.axhline(10,color='#7C8795',ls='--',lw=1)
        positive=bool((q.total_reads>0).all() and (q.summed_starts>0).all())
        scale='log' if positive else 'symlog'
        ax.set_xscale(scale,**({} if positive else {'linthresh':1}))
        ax.set_yscale(scale,**({} if positive else {'linthresh':1}))
        ax.set_xlim(min(40,q.total_reads.min())*.7 if positive else 0,max(40,q.total_reads.max())*1.4)
        ax.set_ylim(min(10,q.summed_starts.min())*.7 if positive else 0,max(10,q.summed_starts.max())*1.4)
        ax.set(xlabel=f'QNAME fragments ({scale} scale)',ylabel=f'Edge/start signatures ({scale} scale)')
        ax.legend(frameon=False,fontsize=9,loc='upper left')
    for flank,ax,letter in [('ingress',axes[1,0],'d'),('egress',axes[1,1],'e')]:
        q=completed_measured[completed_measured.flank.eq(flank)]
        q=q[q.raw_share.notna()&q.start_share.notna()]
        ok=boolean(q.all_pass)
        label(ax,letter,('Entry' if flank=='ingress' else 'Exit')+': sensitivity to repeated start positions')
        ax.fill_between([0,1],[-.1,.9],[.1,1.1],color='#DFE4EB',alpha=.55,zorder=0)
        ax.plot([0,1],[0,1],color='#7C8795',lw=1,ls='--')
        ax.scatter(q.raw_share,q.start_share,c=np.where(ok,PASS,FAIL),s=48,alpha=.85,edgecolors='white',linewidths=.6)
        ax.set(xlim=(-.03,1.03),ylim=(-.03,1.03),xlabel='A-branch share of QNAME fragments',ylabel='A-branch share of edge/start signatures')
        ax.text(.03,.03,'Shading: absolute change <=0.10\nUndefined shares excluded from this panel only.',transform=ax.transAxes,fontsize=9)
    ax=axes[1,2];label(ax,'f','Reasons for failing the local-share guardrails')
    y=np.arange(len(CRITERIA));h=.34
    for flank,delta,col in [('ingress',-.18,'#0072B2'),('egress',.18,'#D55E00')]:
        q=completed_measured[completed_measured.flank.eq(flank)]
        nums=[int((~boolean(q[key])).sum()) for key,_ in CRITERIA]
        bars=ax.barh(y+delta,nums,height=h,color=col,label='Entry' if flank=='ingress' else 'Exit')
        for bar,n in zip(bars,nums):ax.text(n+.25,bar.get_y()+bar.get_height()/2,str(n),va='center',fontsize=9)
    ax.set_yticks(y,[title for _,title in CRITERIA]);ax.invert_yaxis()
    ax.set(xlabel='Completed donors failing each criterion (criteria overlap)',xlim=(0,cert['evaluated_complete_donors']+3))
    ax.legend(frameon=False,fontsize=9,loc='lower right')
    fig.suptitle('SLC7A2 technical feasibility: certified futility under the frozen plan',fontsize=18,weight='bold')
    fig.supxlabel(f"Panels b-f: only {cert['evaluated_complete_donors']} independently certified complete profiles. Analyst guardrails, not validated molecular precision; no new association model.",fontsize=10)
    save(fig,'Figure2_cohort_measurement_audit')

    names=['Entry: '+t for _,t in CRITERIA]+['Exit: '+t for _,t in CRITERIA]+['Controls >=8 /12']
    matrix=np.full((len(donors),len(names)),np.nan)
    for i,donor in enumerate(donors):
        for k,flank in enumerate(['ingress','egress']):
            rows=measured[(measured.donor==donor)&(measured.flank==flank)]
            if len(rows)==1:
                for j,(key,_) in enumerate(CRITERIA):matrix[i,k*6+j]=float(boolean(rows[key]).iloc[0])
        rows=d[d.donor.eq(donor)]
        if len(rows)==1 and pd.notna(rows.control_panel_pass.iloc[0]):
            complete=('controls_source_status' not in rows.columns or rows.controls_source_status.iloc[0]=='all_validated')
            if complete:matrix[i,-1]=float(boolean(rows.control_panel_pass).iloc[0])
    fig,ax=plt.subplots(figsize=(14,15),layout='constrained')
    cm=ListedColormap([FAIL,PASS]);cm.set_bad(MISSING)
    ax.imshow(np.ma.masked_invalid(matrix),cmap=cm,vmin=0,vmax=1,aspect='auto')
    ax.set_yticks(np.arange(len(donors)),[s.replace('HPAP-','') for s in donors],fontsize=8)
    ax.set_yticks(np.arange(-.5,len(donors),1),minor=True)
    ax.set_xticks(np.arange(-.5,len(names),1),minor=True)
    ax.grid(which='minor',color='white',linewidth=.4)
    ax.tick_params(which='minor',bottom=False,left=False)
    ax.set_xticks(np.arange(len(names)),names,rotation=55,ha='right',fontsize=9)
    ax.set_ylabel('Frozen HPAP donor candidates')
    ax.axvline(5.5,color='white',lw=3);ax.axvline(11.5,color='white',lw=3)
    ax.set_title(f"All {len(donors)} candidates; {cert['evaluated_complete_donors']} complete profiles and {cert['unknown_count']} unknown full-profile statuses\nGreen: component passes   Orange: component fails   Gray: unavailable or incomplete source evidence",loc='left',pad=18)
    save(fig,'Figure3_all_donor_gate_components')
    pd.DataFrame(matrix,index=donors,columns=names).to_csv(OUT/'Figure3_source_data.tsv',sep='\t',index_label='donor')
    provenance={'inputs':[{'path':str(p.relative_to(CAL)).replace('\\','/'),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in [fp,dp,CAL/'plans/COHORT_MEASUREMENT_SOURCES40.tsv']],
        'candidate_count':len(donors),'target_donors_with_defined_measurements_including_partial_profiles':int(measured.donor.nunique()),
        'certified_complete_profiles':cert['evaluated_complete_donors'],'complete_donorIDs':sorted(complete_ids),
        'confirmed_complete_profile_technical_passes':cert['confirmed_passes'],'confirmed_target_failures':cert['confirmed_target_both_flank_failures'],
        'unknown_full_profile_count':cert['unknown_count'],'optimistic_maximum_technical_passes':cert['max_possible_joint_passes'],
        'frozen_minimum':cert['min_required'],'panels_b_to_f_use_complete_profiles_only':True,
        'failure_reason_counts_overlap':True,'Figure3_retains_validated_partial_components':True,
        'futility_certificate_path':str(proof['certificate_path'].relative_to(CAL)).replace('\\','/'),
        'futility_certificate_sha256':proof['certificate_sha256'],
        'AA_or_clinical_values_used':False,'no_inferential_intervals_or_models':True}
    (OUT/'Figure2_3_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print(json.dumps(provenance,indent=2))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path)
    main(parser.parse_args().output_dir)
