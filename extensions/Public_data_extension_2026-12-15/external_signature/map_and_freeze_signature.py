from pathlib import Path
import hashlib,json,gzip
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'derived';RAW=ROOT/'downloads'
plan=ROOT.parent/'plans/Analysis_plan.txt'
assert hashlib.sha256(plan.read_bytes()).hexdigest()=='850b8bf20ca612a50f3f5cabb03c31565a844b4aa2a244574a3d59bf337d6310'
allids=pd.read_csv(RAW/'GSE278831_gene_counts.csv.gz',usecols=[0]).iloc[:,0]
de=[]
for name,tag in [('M3KD_vs_SCR','M3KD'),('M14KD_vs_SCR','M14KD')]:
 d=pd.read_csv(OUT/f'DE_{name}.tsv',sep='\t').set_index('mouse_ensembl')
 d=d.rename(columns={c:tag+'_'+c for c in d.columns});de.append(d)
data=de[0].join(de[1],how='outer');assert len(data)==14135
map0=pd.read_csv(RAW/'ensembl_mouse_human_orthologs_current.tsv',sep='\t').rename(columns={
 'Gene stable ID':'mouse_ensembl','Gene name':'mouse_symbol','Human gene stable ID':'human_ensembl',
 'Human gene name':'human_symbol','Human homology type':'orthology_type','Human orthology confidence [0 low, 1 high]':'orthology_confidence'})
map0.to_csv(OUT/'ortholog_mapping_evidence.tsv',sep='\t',index=False)
one=map0[(map0.orthology_type=='ortholog_one2one')&map0.human_ensembl.notna()&map0.human_symbol.notna()].copy().drop_duplicates()
amb_mouse=set(one.groupby('mouse_ensembl').human_ensembl.nunique().loc[lambda s:s>1].index)
amb_human=set(one.groupby('human_ensembl').mouse_ensembl.nunique().loc[lambda s:s>1].index)
amb_symbol=set(one.groupby('human_symbol').human_ensembl.nunique().loc[lambda s:s>1].index)
valid=one[~one.mouse_ensembl.isin(amb_mouse)&~one.human_ensembl.isin(amb_human)&~one.human_symbol.isin(amb_symbol)]
valid=valid.drop_duplicates('mouse_ensembl').set_index('mouse_ensembl')
names=map0[['mouse_ensembl','mouse_symbol']].drop_duplicates('mouse_ensembl').set_index('mouse_ensembl')
data=data.join(valid[['human_ensembl','human_symbol','orthology_type','orthology_confidence']],how='left').join(names)
data['min_abs_logFC']=data[['M3KD_logFC','M14KD_logFC']].abs().min(axis=1)
data['max_FDR']=data[['M3KD_adj.P.Val','M14KD_adj.P.Val']].max(axis=1)
data['arm']=np.where(data.M3KD_logFC>0,'up','down')
passfdr=(data['M3KD_adj.P.Val']<.05)&(data['M14KD_adj.P.Val']<.05)
passlfc=(data.M3KD_logFC.abs()>=.5)&(data.M14KD_logFC.abs()>=.5)
samesign=np.sign(data.M3KD_logFC)==np.sign(data.M14KD_logFC)
data['external_statistics_pass']=passfdr&passlfc&samesign
def exclusion(row):
 if not row.external_statistics_pass:return 'external_FDR_foldchange_or_direction_rule'
 symbol=str(row.mouse_symbol)
 if symbol in ['Mettl3','Mettl14']:return 'manipulated_target'
 if symbol.lower().startswith('mt-'):return 'mitochondrial_gene'
 if symbol.startswith('Rpl') or symbol.startswith('Rps'):return 'ribosomal_structural_gene'
 if row.name in amb_mouse:return 'ambiguous_mouse_to_human'
 if pd.isna(row.human_ensembl):return 'no_unambiguous_named_one_to_one_human_ortholog'
 return ''
data['exclusion_reason']=data.apply(exclusion,axis=1)
ranked=data[data.exclusion_reason==''].reset_index().sort_values(['min_abs_logFC','max_FDR','mouse_ensembl'],ascending=[False,True,True],kind='mergesort')
ranked['arm_rank']=ranked.groupby('arm').cumcount()+1
ranked['selected']=ranked.arm_rank<=50
selected=ranked[ranked.selected].copy()
assert selected.human_symbol.is_unique and selected.human_ensembl.is_unique
counts=selected.groupby('arm').size().to_dict();passed=all(counts.get(a,0)>=10 for a in ['up','down'])
selected.to_csv(OUT/'frozen_external_signature.tsv',sep='\t',index=False)
ranked.to_csv(OUT/'ranked_eligible_signature_genes.tsv',sep='\t',index=False)
data['selected']=data.index.isin(selected.mouse_ensembl)
data.loc[(data.exclusion_reason=='')&~data.selected,'exclusion_reason']='below_fixed_top50_arm_rank'
data=data.reset_index()
allgenes=pd.DataFrame({'mouse_ensembl':allids}).merge(data,how='left',on='mouse_ensembl',validate='one_to_one')
allgenes.loc[allgenes['M3KD_logFC'].isna(),'exclusion_reason']='external_expression_filter'
allgenes.to_csv(OUT/'all_gene_derivation_audit.tsv',sep='\t',index=False)
signature_sha=hashlib.sha256((OUT/'frozen_external_signature.tsv').read_bytes()).hexdigest()
result=dict(main_plan_sha256=hashlib.sha256(plan.read_bytes()).hexdigest(),source='GSE278831',
 mapping='June2026EnsemblBioMart',all_genes=len(allgenes),expressed_genes=len(data),
 shared_direction_FDR_and_effect_pass=int(data.external_statistics_pass.sum()),eligible_mapped_genes=len(ranked),
 selected_genes=len(selected),selected_arms=counts,min_external_arm_gate_passed=passed,
 ortholog_ambiguity=dict(mouse_IDs=len(amb_mouse),human_IDs=len(amb_human),human_symbols=len(amb_symbol)),
 exclusions=allgenes.exclusion_reason.replace('','eligible_selected').value_counts().to_dict(),
 selected_orthology_confidence=selected.orthology_confidence.value_counts(dropna=False).astype(int).to_dict(),
 frozen_signature_sha256=signature_sha,HPAP_data_used=False,
 caution='External input gate only; human expression detectability and programme transferability are separate gates. Shared-control contrasts are not independent experiments. Not exact published ScreenDMT reproduction.')
(OUT/'signature_derivation_summary.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(json.dumps(result,indent=2))
