"""Existing T07 safety audit only; AA used here only, no splice model or gate change."""
from pathlib import Path
import argparse,ast,hashlib,json,sys,os,tempfile
H=Path(__file__).resolve().parent;CAL=H.parent;ROOT=CAL.parent
sys.dont_write_bytecode=True
TEMP_ROOT=CAL/'data/tmp/legacy_T07_runtime';TEMP_ROOT.mkdir(parents=True,exist_ok=True)
for key in ['TMP','TEMP','TMPDIR']:os.environ[key]=str(TEMP_ROOT)
os.environ['MPLCONFIGDIR']=str(TEMP_ROOT/'mplconfig');(TEMP_ROOT/'mplconfig').mkdir(exist_ok=True)
tempfile.tempdir=str(TEMP_ROOT)
import numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
parser=argparse.ArgumentParser();parser.add_argument('--output-dir',type=Path,default=CAL/'legacy_r4_input_audit')
parser.add_argument('--gene-input',type=Path,default=H/'r4_ALL36_CORRECTED_gene_expression56.tsv')
args=parser.parse_args();OUT=args.output_dir.resolve()
assert OUT.is_relative_to(CAL.resolve()),'Outputs must stay in the new CAL folder.'
OUT.mkdir(parents=True,exist_ok=True)
R4=ROOT/'Submission_revision_r4_2026-11-24'
CONTEXT=R4/'pipeline/code/context.py';CONSUMER=R4/'pipeline/code/clinical_corrections.py'
REF=R4/'release/retained_analyses/tables/T07_sorted_alpha_expression_corrected.tsv'
MATCH=R4/'release/retained_analyses/tables/sorted_alpha_matched_donors.tsv'
CORRECTED=args.gene_input.resolve()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
protected={str(p):sha(p) for p in [CONTEXT,CONSUMER,REF,MATCH,ROOT/'data_external/pankbase/hpap_alpha_expression.tsv']}
src=CONTEXT.read_text();snippets=[]
for node in ast.parse(src).body:
    if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id in ['COV','PER10'] for t in node.targets):snippets.append(ast.get_source_segment(src,node))
    if isinstance(node,ast.FunctionDef) and node.name in ['fit','bh']:snippets.append(ast.get_source_segment(src,node))
copied='import numpy as np\nimport statsmodels.api as sm\nfrom statsmodels.stats.multitest import multipletests\n'+'\n\n'.join(snippets)+'\n'
(OUT/'copied_r4_fit_definition.py').write_text(copied)
ns={};exec(compile(copied,'copied_r4_fit_definition.py','exec'),ns)
COV=ns['COV'];fit=ns['fit'];bh=ns['bh']
assert COV==['hba1c','age','male','bmi','isolation_year']
panel=list(pd.read_csv(ROOT/'data_external/pankbase/hpap_alpha_expression.tsv',sep='\t',nrows=0).columns[1:]);assert len(panel)==36
outcomes=['log_aa_increment','canonical_aa','legacy_low']
q=pd.read_csv(MATCH,sep='\t',usecols=['donor']+COV+outcomes+panel).set_index('donor')
def run(data):
    rows=[]
    for outcome in outcomes:
        for gene in panel:
            t=data.dropna(subset=[gene,outcome]).copy()
            t['expression_z']=(t[gene]-t[gene].mean())/t[gene].std()
            t['outcome_z']=(t[outcome]-t[outcome].mean())/t[outcome].std()
            rows.append(dict(phenotype=outcome,gene=gene,**fit(t,'outcome_z',COV+['expression_z'],'expression_z',1,label='corrected gene and outcome SD')))
    result=pd.DataFrame(rows);result['q_BH']=result.groupby('phenotype').p.transform(bh);return result
baseline=run(q);baseline.to_csv(OUT/'T07_baseline_recomputed.tsv',sep='\t',index=False)
reference=pd.read_csv(REF,sep='\t');keys=['phenotype','gene']
assert len(baseline)==len(reference)==108 and not baseline.duplicated(keys).any()
comp=baseline.merge(reference,on=keys,suffixes=('_recomputed','_archived'),validate='one_to_one')
numeric=['n','beta','se','ci_low','ci_high','p','r2','q_BH'];checks={};maxdiff={}
for c in numeric:
    a=comp[c+'_recomputed'].to_numpy(float);b=comp[c+'_archived'].to_numpy(float)
    checks[c]=bool(np.allclose(a,b,rtol=1e-9,atol=1e-11,equal_nan=True));maxdiff[c]=float(np.nanmax(np.abs(a-b)))
checks['status']=bool((comp.status_recomputed==comp.status_archived).all())
comp.to_csv(OUT/'T07_baseline_archived_comparison.tsv',sep='\t',index=False)
qa={'baseline_rows':108,'baseline_checks':checks,'baseline_max_abs_differences':maxdiff,'rtol':1e-9,'atol':1e-11,'baseline_pass':all(checks.values()),'AA_values_used_only_for_existing_reported_models':True,'no_new_splicing_association_model':True,'technical_gates_and_panel_not_changed':True,'protected_input_hashes':protected,'copied_fit_definition_sha256':sha(OUT/'copied_r4_fit_definition.py')}
(OUT/'BASELINE_REPRODUCTION_QA.json').write_text(json.dumps(qa,indent=2)+'\n')
if not qa['baseline_pass']:
    print('STOP: baseline failed archived reproduction; corrected models not run.');sys.exit(1)
fixed=pd.read_csv(CORRECTED,sep='\t').set_index('donor');assert q.index.isin(fixed.index).all()
new=q.copy();new[panel]=fixed.reindex(q.index)[panel]
corrected=run(new);corrected.to_csv(OUT/'T07_corrected_verified_gene_inputs.tsv',sep='\t',index=False)
delta=baseline.merge(corrected,on=keys,suffixes=('_baseline','_corrected'),validate='one_to_one')
for c in numeric:delta['delta_'+c]=delta[c+'_corrected']-delta[c+'_baseline']
delta.to_csv(OUT/'T07_model_and_BH_changes.tsv',sep='\t',index=False)
new.to_csv(OUT/'T07_corrected_matched_inputs.tsv',sep='\t')
unchanged={p:sha(Path(p))==v for p,v in protected.items()};assert all(unchanged.values())
summary={'baseline_pass':True,'model_rows':len(corrected),'matched_donors':len(q),'outcomes':outcomes,'covariates':COV,'gene_family_size':len(panel),'new_splice_model_fitted':False,'r4_inputs_unchanged':all(unchanged.values()),'AA_use_scope':'Safety audit of exactly pre-existing T07 only; no gate/control/feature selection and no new junction association.','genes_with_n_changes':sorted(set(delta.loc[delta.delta_n!=0,'gene'])),'genes_with_coefficient_changes_gt_1e_10':sorted(set(delta.loc[np.abs(delta.delta_beta)>1e-10,'gene'])),'q_values_changed_gt_1e_10':int((np.abs(delta.delta_q_BH)>1e-10).sum()),'minimum_q_by_outcome_baseline':baseline.groupby('phenotype').q_BH.min().to_dict(),'minimum_q_by_outcome_corrected':corrected.groupby('phenotype').q_BH.min().to_dict(),'BH_below_0_05_baseline':int((baseline.q_BH<.05).sum()),'BH_below_0_05_corrected':int((corrected.q_BH<.05).sum()),'software':{'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'statsmodels':sm.__version__}}
(OUT/'LEGACY_T07_AUDIT_SUMMARY.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
