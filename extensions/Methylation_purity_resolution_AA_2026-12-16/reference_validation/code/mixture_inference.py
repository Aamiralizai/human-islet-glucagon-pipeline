"""Array API for the frozen operational mixture proxy; no AA input or file access."""
import sys
sys.dont_write_bytecode=True
from acquire_reference_sources import BASE
from validate_mean_deconvolution import fit
import csv,json
import numpy as np

def load_v3():
    folder=BASE/'validation_v3'
    assert json.loads((folder/'BENCHMARK_RESULT.json').read_text())['status']=='PASS_OPERATIONAL_REFERENCE_MIXTURE_BENCHMARK'
    assert json.loads((folder/'OOD_RESULT.json').read_text())['status']=='PASS_LIMITED_OOD_PROTECTION'
    with np.load(folder/'mean_reference_model_v3.npz',allow_pickle=False) as z:model={k:z[k].copy() for k in z.files}
    with (folder/'markers_final_v3.tsv').open() as f:markers=list(csv.DictReader(f,delimiter='\t'))
    assert list(model['marker_ids'])==[r['marker_id'] for r in markers]
    model['markers']=markers;model['residual_cutoff']=json.loads((folder/'BENCHMARK_RESULT.json').read_text())['residual_gate_q99_from_all_heldout_modes']
    return model

def bootstrap_models(model,n=500,seed=20261216,return_definitions=False):
    """Shared draws may be reused across paired preparations/all donors."""
    rng=np.random.default_rng(seed);classes=list(model['class_labels']);labels=model['reference_class_labels'];donors=model['reference_donor_ids']
    profiles=model['reference_sample_cpg_fractions'];sets={};donor_profiles={}
    for g in classes:
        ids=tuple(sorted(set(donors[labels==g])));sets[g]=ids
        donor_profiles[g]=np.stack([profiles[(labels==g)&(donors==d)].mean(axis=0) for d in ids])
    family_draws={ids:rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=n) for ids in dict.fromkeys(sets.values())}
    sample_weights=np.zeros((n,len(classes),len(donors)))
    for c,g in enumerate(classes):
        for d_index,d in enumerate(sets[g]):
            subset=(labels==g)&(donors==d)
            sample_weights[:,c,subset]=(family_draws[sets[g]][:,d_index]/len(sets[g])/subset.sum())[:,None]
    refs=np.einsum('bcs,slp->bclp',sample_weights,profiles,optimize=True)
    block_ids=[(r['chrom'],int(r['start0'])//10000) for r in model['markers']];unique=list(dict.fromkeys(block_ids));lookup={b:i for i,b in enumerate(unique)}
    draws=rng.multinomial(len(unique),np.full(len(unique),1/len(unique)),size=n)
    weights=draws[:,[lookup[b] for b in block_ids]]
    if return_definitions:
        return (refs,weights),{'reference_sample_weights':sample_weights,'marker_block_weights':weights,
            'class_labels':model['class_labels'],'reference_sample_ids':model['reference_sample_ids'],
            'reference_donor_ids':model['reference_donor_ids'],'reference_class_labels':model['reference_class_labels'],
            'seed':np.array(seed),'n_draws':np.array(n)}
    return refs,weights

def matched_design(class_cpg_means,fractions,coverage):
    f=np.asarray(fractions,dtype=float);c=np.asarray(coverage,dtype=float)
    assert f.shape==c.shape==class_cpg_means.shape[1:]
    assert np.all((f[np.isfinite(f)]>=0)&(f[np.isfinite(f)]<=1))
    assert np.all(c[np.isfinite(c)]>=0)
    valid=np.isfinite(f)&np.isfinite(c)&(c>=5);keep=valid.sum(axis=1)>=8
    masks=valid[keep].astype(float);den=masks.sum(axis=1)
    y=np.where(valid[keep],f[keep],0.).sum(axis=1)/den
    A=np.einsum('clp,lp->lc',class_cpg_means[:,keep,:],masks)/den[:,None]
    return A,y,keep,valid

def infer_one(model,fractions,coverage,cell_type,draws=None):
    """Input arrays follow model.marker_ids and CpG offset0..9; missing=np.nan."""
    classes=list(model['class_labels']);wanted='Pancreas-'+cell_type.title();which=classes.index(wanted)
    A,y,keep,valid=matched_design(model['class_cpg_means'],fractions,coverage)
    counts={g:sum(bool(k) and r['marker_class']==g for k,r in zip(keep,model['markers'])) for g in classes}
    rank=int(np.linalg.matrix_rank(np.vstack([A,np.ones((1,len(classes)))]))) if len(y) else 0
    result={'cell_type':cell_type,'markers_available':int(keep.sum()),'markers_total':len(keep),'fraction_markers_available':float(keep.mean()),
        'class_marker_counts':counts,'design_rank':rank,'interpretation':'Reference-mixture coefficients, not validated absolute cell purity.'}
    if rank<7:
        result.update({'status':'NO_IDENTIFIABLE_FIT','coefficients':None,'eligible_before_transport_gate':False});return result,None
    estimate,resid=fit(A,y);result.update({'status':'FITTED','coefficients':dict(zip(classes,map(float,estimate))),
        'target_cell_coefficient':float(estimate[which]),'residual_RMSE':resid,'residual_cutoff':model['residual_cutoff']})
    if draws is None:draws=bootstrap_models(model)
    refs,weights=draws;boot=np.full((len(refs),7),np.nan)
    for b,(reference,weight) in enumerate(zip(refs,weights)):
        masks=valid[keep].astype(float);aa=np.einsum('clp,lp->lc',reference[:,keep,:],masks)/masks.sum(axis=1)[:,None]
        w=weight[keep];select=w>0
        if np.linalg.matrix_rank(np.vstack([aa[select],np.ones((1,7))]))<7:continue
        try:boot[b]=fit(aa[select]*np.sqrt(w[select,None]),y[select]*np.sqrt(w[select]))[0]
        except AssertionError:continue
    successful=np.isfinite(boot).all(axis=1);lo,hi=np.quantile(boot[successful,which],[.025,.975]) if successful.any() else (np.nan,np.nan)
    result.update({'bootstrap_draws':len(refs),'bootstrap_valid_draws':int(successful.sum()),'bootstrap_failed_draws':int((~successful).sum()),
        'conditional_bootstrap_lower':float(lo),'conditional_bootstrap_upper':float(hi),
        'uncertainty_scope':'Fixed-marker reference-donor plus10kb-block bootstrap; not calibrated absolute-purity confidence limits.'})
    gate=bool(keep.mean()>=.8 and min(counts.values())>=10 and estimate[which]>=.75 and resid<=model['residual_cutoff'] and np.isfinite(lo) and lo>.5)
    result['eligible_before_transport_gate']=gate
    return result,boot
