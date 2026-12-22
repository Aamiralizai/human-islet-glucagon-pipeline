from pathlib import Path
import json,hashlib,csv,re
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parent
gate=json.loads((ROOT/'qa/measurement_gate.json').read_text())
checks=[]
def ck(name,ok,details=None):
 checks.append(dict(check=name,passed=bool(ok),details=details))
 if not ok:raise AssertionError(name)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
ck('Addendum hash unchanged',sha(BASE/'plans/Orthogonal_patchseq_addendum.txt')=='f2e73b5dab5306f27a929185319accac5f9a5c7038d7fcda55cd65d6c650a0b4')
ck('Every input hash unchanged',all(sha(BASE/item['path'])==item['sha256'] for item in gate['input_hashes'].values()))
C=pd.read_csv(ROOT/'data/eligible_cell_counts.csv.gz',index_col=0)
meta=pd.read_csv(ROOT/'data/cell_eligibility_and_qc.tsv',sep='\t').set_index('cell_id')
original=pd.read_csv(BASE/'validation_search/patchseq2020_alpha_corrected_metadata.tsv',sep='\t').set_index('cell_id')
ck('Counts dimensions539cells48925genes',C.shape==(48925,539))
ck('Cell gene counts are finite nonnegative integers',np.isfinite(C.values).all() and (C.values>=0).all() and np.allclose(C.values,C.values.round()))
ck('Count cells exactly match original agent strict flags',set(C.columns)==set(original.index[original.strict_eligible_all_glucose]))
ck('No cell or gene duplicate labels',C.index.is_unique and C.columns.is_unique)
ct={}
for name in ['patchseq2020_cell_typing_merged.csv','patchseq2020_cell_typing_FACS_endocrine.csv']:
 for r in csv.reader((BASE/'validation_search/downloads'/name).open(),delimiter='\t'):
  if r[0] in ct:ck('Repeated author annotation consistent '+r[0],ct[r[0]]==r[1])
  ct[r[0]]=r[1]
ck('Every analysed cell has final author alpha annotation',all(ct[meta.loc[c,'name']]=='alpha' for c in C.columns))
ck('Fresh flags preserved',meta.loc[C.columns].Cryopreserved.eq('No').all())
ck('Author patched flags preserved',meta.loc[C.columns].Patched.eq('Yes').all())
ck('Author healthy/T2D diagnosis retained',meta.loc[C.columns].DiabetesStatus.isin(['healthy','T2D']).all())
ck('Adults only',meta.loc[C.columns].Age.ge(18).all())
ck('All functional values finite',np.isfinite(meta.loc[C.columns,'NormalizedTotalCapacitance_fF/pF']).all())
QC=meta.loc[C.columns]
ck('Raw library sums independently match stored RNA QC',np.allclose(C.sum(axis=0).loc[QC.index],QC.recomputed_library_size))
ck('Detected gene counts independently match stored RNA QC',np.array_equal((C>0).sum(axis=0).loc[QC.index],QC.recomputed_detected_genes))
coverage=[]
for condition in [1.,5.,10.]:
 subset=QC.loc[QC.Glucose_mM.eq(condition)]
 n=subset.groupby('DonorID').size()
 coverage.append(dict(condition_mM=condition,cells=len(subset),donors_at_least_one=len(n),
  donors_at_least_three=int((n>=3).sum()),cells_in_three_cell_donors=int(n[n>=3].sum())))
ck('All condition coverage counts independently reproduced',coverage==gate['condition_coverage'])
selected=sorted(coverage,key=lambda x:(-x['donors_at_least_three'],{5.:0,1.:1,10.:2}[x['condition_mM']]))[0]['condition_mM']
ck('Coverage-only condition selection1mM',selected==gate['selected_primary_condition_mM']==1.)
program=pd.read_csv(ROOT/'results/frozen_programme_annotation_audit.tsv',sep='\t')
ck('Frozen HPAP46gene set retained',len(program)==46 and program.mouse_ensembl.is_unique)
ck('All10up and35down represented',program.loc[program.represented_in_annotation].arm.value_counts().to_dict()=={'down':35,'up':10})
HB=pd.read_csv(BASE/'results/frozen_score_background.tsv',sep='\t').gene
intersection=set(HB)&set(C.index)
missing=[g for g in HB if g not in C.index]
pd.DataFrame({'missing_HPAProoted_gene':missing}).to_csv(ROOT/'results/missing_hpap_background_genes.tsv',sep='\t',index=False)
ck('Exact background intersection19717of29771',len(intersection)==19717 and len(HB)==29771)
ck('Shared background below80percent',len(intersection)/len(HB)<.8 and np.isclose(gate['shared_background_fraction'],len(intersection)/len(HB)))
ck('Locked gate recorded failure',not gate['gene_gate_passed'] and gate['status'].startswith('STOP'))
ck('No outcome model fitted',gate['no_new_outcome_association_fitted'] is True and not (ROOT/'results/patchseq_donor_features.tsv').exists())
ck('No fallback genes or alternate-condition model created',not (ROOT/'results/primary_models.tsv').exists())
categories={
 'Ensembl_ID_like':sum(str(g).startswith('ENSG') for g in missing),
 'LINC_prefix':sum(str(g).startswith('LINC') for g in missing),
 'RP_clone_prefix':sum(bool(re.match(r'^RP\d',str(g))) for g in missing),
 'AC_AL_AP_annotation_prefix':sum(bool(re.match(r'^(AC|AL|AP)\d',str(g))) for g in missing)}
result=dict(date='2026-12-15',passed=sum(c['passed'] for c in checks),total=len(checks),checks=checks,
 verified_stop=True,missing_background_genes=len(missing),missing_name_patterns=categories,
 interpretation='The fixed rank-background transportability gate failed. No orthogonal programme-outcome association was fitted, so this stage gives no positive or negative biological association evidence.')
(ROOT/'qa/stop_verification.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(json.dumps({k:v for k,v in result.items() if k!='checks'},indent=2))
