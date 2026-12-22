"""Locked, outcome-association-free Patch-seq extraction and measurement gate."""
from pathlib import Path
from datetime import datetime,timezone
import csv,io,tarfile,json,re,hashlib
import numpy as np,pandas as pd
from scipy.stats import rankdata
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parent
for sub in ['data','results','qa']: (ROOT/sub).mkdir(parents=True,exist_ok=True)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
plan=BASE/'plans/Orthogonal_patchseq_addendum.txt'
assert sha(plan)=='f2e73b5dab5306f27a929185319accac5f9a5c7038d7fcda55cd65d6c650a0b4'
source=BASE/'validation_search'
paths=dict(counts=source/'downloads/patchseq2020_patched_counts.tab.tar.gz',
 metadata=source/'patchseq2020_alpha_corrected_metadata.tsv',
 author_qc=source/'patchseq2020_author_QC_code.py.txt',
 celltypes=source/'downloads/patchseq2020_cell_typing_merged.csv',
 celltypes_facs=source/'downloads/patchseq2020_cell_typing_FACS_endocrine.csv',
 overlap=source/'patchseq2020_donor_eligibility_overlap.csv',
 programme=BASE/'results/frozen_human_programme.tsv',
 hpap_background=BASE/'results/frozen_score_background.tsv',
 aliases=BASE/'external_signature/downloads/ensembl_frozen_signature_human_aliases.tsv')
assert sha(paths['counts'])=='5166647d9e5e321ab5021dd863416d68bc67d5a05fb3bf8da1b8b36838b1aa85'
M=pd.read_csv(paths['metadata'],sep='\t').set_index('cell_id')
assert M.index.is_unique and M.cell_type.eq('alpha').all()
U=pd.read_csv(paths['programme'],sep='\t');assert len(U)==46
A=pd.read_csv(paths['aliases'],sep='\t').fillna('')
HB=pd.read_csv(paths['hpap_background'],sep='\t').gene.tolist()
outcome_col='NormalizedTotalCapacitance_fF/pF'
numcols=[outcome_col,'Glucose_mM','Age','Body mass index (BMI):','Glycated hemoglobin (HbA1c)']
for col in numcols:M[col]=pd.to_numeric(M[col].astype(str).str.replace(',','',regex=False),errors='coerce')
def reasons(row):
 r=[]
 if row.Cryopreserved!='No' or str(row.DonorID).startswith('cryo_'):r.append('not_fresh_author_flag')
 if row.Patched!='Yes':r.append('not_author_patched')
 if row.cell_type!='alpha':r.append('not_final_author_alpha')
 if not np.isfinite(row.Age) or row.Age<18:r.append('not_verified_adult')
 if row.DiabetesStatus not in ['healthy','T2D']:r.append('not_author_healthy_or_T2D')
 if row.Sex not in ['M','F']:r.append('missing_sex')
 if not all(np.isfinite(row[c]) for c in numcols):r.append('missing_outcome_condition_or_covariate')
 if row['Glucose_mM'] not in [1.,5.,10.]:r.append('outside_fixed_glucose_conditions')
 return ';'.join(r)
M['new_exclusion_reasons']=M.apply(reasons,axis=1)
M['base_eligible']=M.new_exclusion_reasons.eq('')
eligible_cells=M.index[M.base_eligible].tolist()
with tarfile.open(paths['counts'],'r:gz') as archive:
 members=[m for m in archive.getmembers() if m.isfile() and not Path(m.name).name.startswith('._')]
 assert len(members)==1
 member=members[0]
 with archive.extractfile(member) as binary:
  header=binary.readline().decode().rstrip('\n\r').split('\t')
  first=binary.readline().decode().rstrip('\n\r').split('\t')
  assert len(first)==len(header)+1
 count_cells=header
 assert len(count_cells)==len(set(count_cells))
 assert set(eligible_cells).issubset(set(count_cells))
 with archive.extractfile(member) as binary:
  C=pd.read_csv(binary,sep='\t',header=0,names=['gene']+count_cells,
      usecols=['gene']+eligible_cells,index_col=0)
C=C.loc[:,eligible_cells]
assert C.index.is_unique and C.columns.is_unique and np.isfinite(C.values).all() and (C.values>=0).all()
assert np.allclose(C.values,C.values.round())
special=C.index.str.startswith(('ERCC-','__'))
endogenous=C.loc[~special].copy()
assert (endogenous.sum(0)>0).all()
M.loc[eligible_cells,'recomputed_library_size']=endogenous.sum(0)
M.loc[eligible_cells,'recomputed_detected_genes']=(endogenous>0).sum(0)
M.loc[eligible_cells,'recomputed_nonzero_counts']= (endogenous>=1).sum(0)
M.reset_index().to_csv(ROOT/'data/cell_eligibility_and_qc.tsv',sep='\t',index=False)
C.to_csv(ROOT/'data/eligible_cell_counts.csv.gz',compression='gzip')
coverage=[]
for condition in [1.,5.,10.]:
 subset=M.loc[M.base_eligible & M.Glucose_mM.eq(condition)]
 cells=subset.groupby('DonorID').size()
 coverage.append(dict(condition_mM=condition,cells=len(subset),donors_at_least_one=len(cells),
   donors_at_least_three=int((cells>=3).sum()),cells_in_three_cell_donors=int(cells[cells>=3].sum())))
priority={5.:0,1.:1,10.:2}
chosen=sorted(coverage,key=lambda r:(-r['donors_at_least_three'],priority[r['condition_mM']]))[0]['condition_mM']
pd.DataFrame(coverage).to_csv(ROOT/'results/condition_coverage.tsv',sep='\t',index=False)
all_alias_ids={}
def aliases(rows):
 return {n.strip() for v in rows['Gene Synonym'] for n in re.split('[,;|]',v) if n.strip()}
for gid,rows in A.groupby('Gene stable ID'):
 for name in aliases(rows):all_alias_ids.setdefault(name,set()).add(gid)
matched=[];methods=[]
for row in U.itertuples():
 rows=A.loc[A['Gene stable ID']==row.human_ensembl]
 if row.human_ensembl in endogenous.index:candidates=[row.human_ensembl];method='human_stable_ID'
 elif row.human_symbol in endogenous.index:candidates=[row.human_symbol];method='approved_symbol'
 else:
  names=(set(rows['Gene name'])|set(rows['HGNC symbol']))-{''}
  candidates=sorted(names&set(endogenous.index));method='same_stable_ID_approved_symbol'
  if not candidates:
   candidates=sorted(v for v in aliases(rows)&set(endogenous.index) if all_alias_ids[v]=={row.human_ensembl})
   method='unique_verified_Ensembl_synonym'
 matched.append(candidates[0] if len(candidates)==1 else '')
 methods.append(method if len(candidates)==1 else ('ambiguous' if candidates else 'missing_annotation'))
U['matched_patchseq_gene']=matched;U['patchseq_match_method']=methods
U['represented_in_annotation']=U.matched_patchseq_gene.ne('')
assert U.loc[U.represented_in_annotation,'matched_patchseq_gene'].is_unique
U.to_csv(ROOT/'results/frozen_programme_annotation_audit.tsv',sep='\t',index=False)
background=[g for g in HB if g in endogenous.index]
arm_counts=U.loc[U.represented_in_annotation].arm.value_counts().to_dict()
background_fraction=len(background)/len(HB)
passed=arm_counts.get('up',0)==10 and arm_counts.get('down',0)>=np.ceil(.8*36) and background_fraction>=.8
gate=dict(date='2026-12-15',recorded_utc=datetime.now(timezone.utc).isoformat(),
 addendum_sha256=sha(plan),input_hashes={k:dict(path=str(p.relative_to(BASE)),sha256=sha(p)) for k,p in paths.items()},
 source_gene_rows=len(C),source_selected_cells=C.shape[1],excluded_spikein_or_summary_rows=int(special.sum()),
 endogenous_annotated_genes=len(endogenous),condition_coverage=coverage,selected_primary_condition_mM=chosen,
 programme_annotation_arms=arm_counts,signature_annotation_matches=U.patchseq_match_method.value_counts().to_dict(),
 hpap_background_genes=len(HB),shared_background_genes=len(background),shared_background_fraction=background_fraction,
 gene_gate_passed=bool(passed),no_new_outcome_association_fitted=True,
 QC='Final author alpha annotations exclude fail_qc; fresh/patched/adult/complete metadata; raw annotated zero-count genes retained. No response-magnitude exclusions. Endogenous counts exclude ERCC- and HTSeq __ summary rows.',
 source_units='NormalizedTotalCapacitance_fF/pF: femtofarads per picofarad cell capacitance',
 interpretation='Matched-RNA extension of a previously used HumanIslets donor resource, not a new independent cohort or equivalent-AA replication.')
if not passed:
 gate['status']='STOP: fixed programme/background annotation gate failed; no association fitted'
 (ROOT/'qa/measurement_gate.json').write_text(json.dumps(gate,indent=2)+'\n')
 print(json.dumps(gate,indent=2));raise SystemExit(0)
U=U.loc[U.represented_in_annotation].copy()
pd.Series(background,name='gene').to_csv(ROOT/'results/frozen_patchseq_background.tsv',sep='\t',index=False)
groups=[];PB=[]
for condition in [1.,5.,10.]:
 subset=M.loc[M.base_eligible & M.Glucose_mM.eq(condition)]
 for donor,frame in subset.groupby('DonorID',sort=True):
  assert all(frame[c].nunique()==1 for c in ['DiabetesStatus','Age','Sex','Body mass index (BMI):','Glycated hemoglobin (HbA1c)'])
  raw=endogenous.loc[:,frame.index].sum(1)

  cpm=raw/float(raw.sum())*1e6
  rank=pd.Series(rankdata(np.log1p(cpm.loc[background].to_numpy()),method='average')/len(background),index=background)
  ups=U.loc[U.arm=='up','matched_patchseq_gene'];downs=U.loc[U.arm=='down','matched_patchseq_gene']
  assert set(ups).issubset(rank.index) and set(downs).issubset(rank.index)
  score=float(rank.loc[ups].mean()-rank.loc[downs].mean())
  key=f'{donor}@{int(condition)}mM';PB.append(pd.Series(raw,name=key))
  row=frame.iloc[0]
  groups.append(dict(donor=donor,condition_mM=condition,n_cells=len(frame),diagnosis=row.DiabetesStatus,
   age=float(row.Age),male=float(row.Sex=='M'),bmi=float(row['Body mass index (BMI):']),hba1c=float(row['Glycated hemoglobin (HbA1c)']),
   exocytosis_mean=float(frame[outcome_col].mean()),exocytosis_median=float(frame[outcome_col].median()),
   exocytosis_min=float(frame[outcome_col].min()),exocytosis_max=float(frame[outcome_col].max()),
   median_detected_genes=float(frame.recomputed_detected_genes.median()),median_library_size=float(frame.recomputed_library_size.median()),
   median_author_n_genes_1=float(pd.to_numeric(frame.n_genes_1,errors='coerce').median()),
   median_author_all_counts=float(pd.to_numeric(frame.all_counts,errors='coerce').median()),
   programme_raw=score))
D=pd.DataFrame(groups)
primary=D.condition_mM.eq(chosen)&D.n_cells.ge(3)
mu=float(D.loc[primary,'programme_raw'].mean());sd=float(D.loc[primary,'programme_raw'].std(ddof=1))
if not np.isfinite(sd) or sd<=0:
 gate['status']='STOP: zero/nonfinite primary programme SD';gate['score_gate_passed']=False
else:
 D['programme_z']=(D.programme_raw-mu)/sd
 D['ln_detected_genes']=np.log(D.median_detected_genes)
 D['ln_library_size']=np.log(D.median_library_size)
 D['primary_orthogonal_eligible']=primary
 D.to_csv(ROOT/'results/patchseq_donor_features.tsv',sep='\t',index=False)
 pd.concat(PB,axis=1).to_csv(ROOT/'data/patchseq_donor_pseudobulk.csv.gz',compression='gzip')
 gate['score_gate_passed']=True;gate['status']='Measurement gate passed; association not fitted'
 gate['primary_donors']=int(primary.sum());gate['primary_groups']=D.loc[primary].diagnosis.value_counts().to_dict()
 gate['score_scaling']=dict(mean=mu,SD=sd,sample='Primary eligible donors at coverage-selected condition; fixed for all sensitivities/conditions')
(ROOT/'qa/measurement_gate.json').write_text(json.dumps(gate,indent=2)+'\n',encoding='utf-8')
print(json.dumps(gate,indent=2))
