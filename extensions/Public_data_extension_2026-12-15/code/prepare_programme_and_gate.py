"""Outcome-blind ortholog matching, donor eligibility and programme scoring."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib, json, re
import numpy as np
import pandas as pd

BASE=Path(__file__).resolve().parents[1]
OUT=BASE/'results'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
lock=json.loads((BASE/'plans/Analysis_plan_lock.json').read_text(encoding='utf-8-sig'))
assert sha(BASE/'plans/Analysis_plan.txt')==lock['sha256']
paths={
 'signature':BASE/'external_signature/derived/frozen_external_signature.tsv',
 'aliases':BASE/'external_signature/downloads/ensembl_frozen_signature_human_aliases.tsv',
 'counts':BASE/'hpap_preflight/alpha_donor_raw_count_sums.csv.gz',
 'mean_log':BASE/'hpap_preflight/alpha_donor_mean_log_normalized.csv.gz',
 'qc':BASE/'hpap_preflight/alpha_donor_qc.csv',
 'clinical':OUT/'frozen_primary_clinical.tsv'}
S=pd.read_csv(paths['signature'],sep='\t')
A=pd.read_csv(paths['aliases'],sep='\t').fillna('')
C=pd.read_csv(paths['counts'],index_col=0)
E=pd.read_csv(paths['mean_log'],index_col=0)
Q=pd.read_csv(paths['qc']).set_index('donor')
F=pd.read_csv(paths['clinical'],sep='\t').set_index('donor')
assert C.index.is_unique and C.columns.is_unique
assert S.human_symbol.is_unique and S.mouse_ensembl.is_unique
assert set(S.arm)=={'up','down'}
assert S.orthology_type.eq('ortholog_one2one').all()
assert C.index.equals(E.index) and C.columns.equals(E.columns)
assert (C.to_numpy()>=0).all() and np.allclose(C,C.round())
assert np.allclose(C.sum(0).reindex(Q.index),Q.pseudobulk_library_size)

def synonyms(rows):
    return set(value.strip() for raw in rows['Gene Synonym']
               for value in re.split('[,;|]',raw) if value.strip())


all_alias_ids={}
for gid,rows in A.groupby('Gene stable ID'):
    for name in synonyms(rows):all_alias_ids.setdefault(name,set()).add(gid)
matched=[];methods=[]
for row in S.itertuples():
    rows=A[A['Gene stable ID']==row.human_ensembl]
    if row.human_ensembl in C.index:
        candidates=[row.human_ensembl];method='stable_Ensembl_ID'
    elif row.human_symbol in C.index:
        candidates=[row.human_symbol];method='approved_symbol'
    else:
        approved=set(rows['HGNC symbol'])|set(rows['Gene name']);approved.discard('')
        candidates=sorted(approved&set(C.index));method='same_stable_ID_approved_symbol'
        if not candidates:
            candidates=sorted(n for n in synonyms(rows)&set(C.index)
                              if all_alias_ids[n]=={row.human_ensembl})
            method='unique_verified_Ensembl_synonym'
    matched.append(candidates[0] if len(candidates)==1 else '')
    methods.append(method if len(candidates)==1 else ('ambiguous' if candidates else 'not_found'))
S['matched_hpap_gene']=matched;S['human_match_method']=methods
assert S.loc[S.matched_hpap_gene.ne(''),'matched_hpap_gene'].is_unique

J=F.join(Q,how='inner')
J['ln_median_features']=np.log(J.median_nFeature_RNA.where(J.median_nFeature_RNA>0))
J['ln_median_UMI']=np.log(J.median_nCount_RNA.where(J.median_nCount_RNA>0))
J['chemistry_v3']=J.chemistry.map({'10Xv3':1.,'10Xv2':0.})
cov=['hba1c','age','male','bmi','isolation_year','ln_median_features','chemistry_v3']
J['primary_molecular_eligible']=(J.n_alpha_cells>=50)&J[cov+['log_aa_increment']].notna().all(1)
J['eligibility_reason']=np.where(J.n_alpha_cells<50,'fewer_than_50_alpha_cells',
 np.where(J[cov+['log_aa_increment']].isna().any(axis=1),'missing_covariate_or_outcome','eligible'))
J.reset_index().to_csv(OUT/'molecular_eligibility.tsv',sep='\t',index=False)
primary=J.index[J.primary_molecular_eligible]
assert len(primary)>0
CPM=C.div(C.sum(0),axis=1)*1e6
background=C.index[C.loc[:,primary].sum(1)>0]
rank=CPM.loc[background].rank(axis=0,method='average')/len(background)
S['present_in_HSAP_object']=S.matched_hpap_gene.ne('')
S['fraction_primary_donors_CPM_gt1']=S.matched_hpap_gene.map((CPM.loc[:,primary]>1).mean(1))
S['human_measurable']=S.present_in_HSAP_object & (S.fraction_primary_donors_CPM_gt1>=.20)
S['mapping_and_detection_reason']=np.where(~S.present_in_HSAP_object,'absent_or_ambiguous_human_gene',
 np.where(S.fraction_primary_donors_CPM_gt1<.20,'CPM_gt1_in_fewer_than_20pct_primary_donors','eligible'))
S.to_csv(OUT/'programme_gene_measurability.tsv',sep='\t',index=False)
use=S[S.human_measurable].copy();counts=use.arm.value_counts().to_dict()
passed=counts.get('up',0)>=10 and counts.get('down',0)>=10
result=dict(date='2026-12-15',recorded_utc=datetime.now(timezone.utc).isoformat(),
 stage='Before new programme-outcome association',plan_sha256=lock['sha256'],
 input_hashes={k:dict(path=str(p.relative_to(BASE)),sha256=sha(p)) for k,p in paths.items()},
 n_all_annotated_donors=len(Q),n_functionally_linked=len(J),n_primary_molecular=len(primary),
 linked_groups=J.group.value_counts().to_dict(),primary_groups=J.loc[primary].group.value_counts().to_dict(),
 primary_chemistry=J.loc[primary].chemistry.value_counts().to_dict(),n_background_genes=len(background),
 external_signature_arms=S.arm.value_counts().to_dict(),measurable_arms=counts,
 orthology_confidence_zero=int(S.orthology_confidence.eq(0).sum()),
 symbol_matches=S.human_match_method.value_counts().to_dict(),gate_passed=bool(passed),
 gate_rule='At least 10 fixed, one-to-one mapped, measurable genes per arm',
 result='Proceed with frozen primary test' if passed else
        'STOP: programme not measurable by fixed rule; no outcome association')
if passed:
    ups=use.loc[use.arm=='up','matched_hpap_gene'];downs=use.loc[use.arm=='down','matched_hpap_gene']
    scores=rank.loc[ups].mean(0)-rank.loc[downs].mean(0)
    mean=float(scores.loc[primary].mean());sd=float(scores.loc[primary].std(ddof=1));assert sd>0
    J['programme_raw']=scores.reindex(J.index);J['programme_z']=(J.programme_raw-mean)/sd
    signed=E.loc[ups].mean(0)-E.loc[downs].mean(0)
    emean=float(signed.loc[primary].mean());esd=float(signed.loc[primary].std(ddof=1));assert esd>0
    J['mean_log_programme_z']=(signed.reindex(J.index)-emean)/esd
    result['score_scaling']=dict(rank_score_mean=mean,rank_score_SD=sd,
       mean_log_score_mean=emean,mean_log_score_SD=esd)
    use.to_csv(OUT/'frozen_human_programme.tsv',sep='\t',index=False)
    pd.Series(background,name='gene').to_csv(OUT/'frozen_score_background.tsv',sep='\t',index=False)
    J.reset_index().to_csv(OUT/'programme_donor_features.tsv',sep='\t',index=False)
(BASE/'qa/programme_measurability_gate.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(json.dumps(result,indent=2))
