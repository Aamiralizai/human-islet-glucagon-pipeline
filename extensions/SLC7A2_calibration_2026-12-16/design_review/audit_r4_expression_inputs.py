"""Gene-only r4 input audit. No phenotype values, fits, or r4 mutations."""
from pathlib import Path
from collections import Counter
import csv,gzip,hashlib,json,math,re,argparse
H=Path(__file__).resolve().parent;ROOT=H.parent.parent
parser=argparse.ArgumentParser();parser.add_argument('--output-dir',type=Path,default=H)
OUT=parser.parse_args().output_dir.resolve();assert OUT.is_relative_to(H.parent.resolve())
OUT.mkdir(parents=True,exist_ok=True)
BASE=ROOT/'SLC7A2_splicing_pilot_2026-12-15';R4=ROOT/'Submission_revision_r4_2026-11-24'
def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def save(name,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
matrix=ROOT/'data_external/pankbase/hpap_alpha_expression.tsv'
old=read(matrix);panel=[k for k in old[0] if k!='donor'];assert len(panel)==36
old={r['donor']:r for r in old};assert len(old)==56
restored=R4/'pipeline/evidence_inputs/CACNA1C_restored_expression.tsv'
ca={r['donor']:r for r in read(restored)}
legacy_map=json.loads((ROOT/'data_external/pankbase/ensembl_symbol_cache.json').read_text())
gtf=BASE/'annotation/measurement_estimand_audit/historical_reference/gencode.v39.annotation.gtf.gz'
reference={};canonical={}
with gzip.open(gtf,'rt') as f:
    for line in f:
        if line.startswith('#'):continue
        c=line.rstrip().split('\t')
        if c[2]!='gene':continue
        a=dict(re.findall(r'(\w+) "([^"]*)"',c[8]));reference[a['gene_id'].split('.')[0]]=a
        if a['gene_name'] in panel:
            assert a['gene_name'] not in canonical;canonical[a['gene_name']]=a['gene_id']
assert set(canonical)==set(panel)
mapping=[]
for sym in panel:
    g=legacy_map[sym];a=reference.get(g)
    mapping.append({'requested_symbol':sym,'cached_stable_gene_id':g,'cached_ID_GENCODE39_gene_name':a.get('gene_name') if a else None,'symbol_matches_reference':bool(a and a['gene_name']==sym),'GENCODE39_canonical_versioned_gene_id':canonical[sym],'r4_uses_restored_table':sym=='CACNA1C'})
assert [r['requested_symbol'] for r in mapping if not r['symbol_matches_reference']]==['CACNA1C']
save('r4_panel_symbol_mapping_GENCODE39_audit.tsv',mapping)
manifest=H/'FULL_GENE_RECOVERY_MANIFEST56.json';rec=json.loads(manifest.read_text())
assert rec['verified_files']==56 and rec['failed_files']==0
metadata=H/'GENE_SOURCE_AND_CACHE_AUDIT56.json';sources={r['donor']:r for r in json.loads(metadata.read_text())['records']}
cohort=BASE/'annotation/additional_bulk_source_audit/hpap_cohort_overlap56.tsv'
candidates={r['donor'] for r in read(cohort) if r['AA_primary112_available']=='True'}
rows=[];corrected=[];prefix=[];need=set(canonical.values())
for d in sorted(old):
    full=H/'full_gene_tables'/f'{d}.rsem.genes.results.tsv';raw=full.read_bytes();src=sources[d]
    assert len(raw)==src['source_size'] and hashlib.md5(raw).hexdigest()==src['source_md5']
    cache=ROOT/'data_external/pankbase/rnaseq'/f'{d}.tsv.gz';cached=cache.read_bytes()
    prefix.append({'donor':d,'cached_path':str(cache),'full_path':str(full),'cached_bytes':len(cached),'full_bytes':len(raw),'cached_is_exact_full_prefix':raw.startswith(cached),'cached_is_complete':cached==raw,'cached_sha256':hashlib.sha256(cached).hexdigest(),'full_sha256':hashlib.sha256(raw).hexdigest()})
    found={}
    for line in raw.decode().splitlines()[1:]:
        gid=line.partition('\t')[0]
        if gid in need:found[gid]=line.split('\t')
    assert set(found)==need;new={'donor':d}
    for sym in panel:
        gid=canonical[sym];tpm=float(found[gid][5]);log=math.log2(tpm+1)
        legacy=float(old[d][sym]) if old[d][sym] else None
        effective=float(ca[d]['CACNA1C']) if sym=='CACNA1C' and ca.get(d,{}).get('CACNA1C') else legacy if sym!='CACNA1C' else None
        changed=effective is None or abs(effective-log)>1e-12
        rows.append({'donor':d,'candidate40_availability_flag_only':d in candidates,'gene':sym,'canonical_GENCODE39_gene_id':gid,'publisher_TPM':tpm,'verified_log2_TPM_plus1':log,'original_panel_log2_TPM_plus1':legacy,'r4_effective_log2_TPM_plus1':effective,'r4_effective_missing':effective is None,'verified_missing':False,'changed_r4_input':changed,'change_kind':'newly_available' if effective is None else 'numeric_changed' if changed else 'unchanged','CACNA1C_restored_TPM_match':abs(float(ca[d]['TPM'])-tpm)<=1e-12 if sym=='CACNA1C' else None});new[sym]=log
    corrected.append(new)
assert len(rows)==2016
save('r4_all36_gene_value_comparison56.tsv',rows);save('r4_ALL36_CORRECTED_gene_expression56.tsv',corrected);save('r4_original_cache_prefix_comparison56.tsv',prefix)
summary=[]
for subset,ds in [('all56',set(old)),('candidate40',candidates)]:
    for sym in panel:
        rr=[r for r in rows if r['donor'] in ds and r['gene']==sym]
        summary.append({'subset':subset,'gene':sym,'expected_donors':len(rr),'r4_expression_present':sum(not r['r4_effective_missing'] for r in rr),'verified_expression_present':len(rr),'changed_values':sum(r['changed_r4_input'] for r in rr),'numeric_changes':sum(r['change_kind']=='numeric_changed' for r in rr),'newly_available':sum(r['change_kind']=='newly_available' for r in rr)})
save('r4_gene_input_eligibility_impact.tsv',summary)
q={'status':'completed_gene_inputs_only','compared_donor_gene_values':len(rows),'changed_by_gene':dict(Counter(r['gene'] for r in rows if r['changed_r4_input'])),'change_types':dict(Counter(r['change_kind'] for r in rows)),'CACNA1C_restoration_all56_matches':all(r['CACNA1C_restored_TPM_match'] and not r['changed_r4_input'] for r in rows if r['gene']=='CACNA1C'),'cache_complete':sum(r['cached_is_complete'] for r in prefix),'cache_exact_prefix':sum(r['cached_is_exact_full_prefix'] for r in prefix),'phenotype_values_read':False,'biological_models_fitted':False,'r4_modified':False,'matrix_sha256':sha(matrix),'restored_CACNA1C_sha256':sha(restored),'consumer_sha256':sha(R4/'pipeline/code/clinical_corrections.py'),'source_audit_sha256':sha(metadata),'recovery_manifest_sha256':sha(manifest),'impact_scope':'T07 affected gene fits and within-phenotype BH need reassessment. Primary clinical AA fits do not use expression.'}
(OUT/'R4_EXPRESSION_INPUT_IMPACT.json').write_text(json.dumps(q,indent=2)+'\n');print(json.dumps(q,indent=2));print([r for r in summary if r['changed_values']])
