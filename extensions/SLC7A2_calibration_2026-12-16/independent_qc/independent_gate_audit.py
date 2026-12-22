"""Independent raw-SAM replay of frozen SLC7A2 technical gates; no phenotype input.

Default: four pilot targets and all 48 frozen control windows.
Optional --profile-manifest: TSV containing donor and local_sam (absolute or CAL-relative).
For a cohort, also supply --control-profile-manifest (donor,event_id,local_sam).
Coordinates/genes always come from the frozen control selection, never that mapping.
No engine/pilot modules are imported and no alignments are downloaded or modified.
"""
import argparse, collections, csv, datetime, gzip, hashlib, json, math, re
from fractions import Fraction
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from release_inputs import calibration_donors

HERE=Path(__file__).resolve().parent
CAL=HERE.parent
PILOT=CAL.parent/'SLC7A2_splicing_pilot_2026-12-15'
GATES=CAL/'design_review/PROPOSED_GATES_v1.json'
FROZEN_GATES='40aa01f1c05ca0b35bb7f3259d90827442f7faad816c421d79ad1e06a22d9656'
CLARIFICATION=HERE/'START_CLUSTER_CLARIFICATION_v1.json'
FROZEN_CLARIFICATION='615b13164cc1d14dc796d5fec442598a950b668c1119959f71d5012d57e310e5'
FROZEN_COORDINATES='cbee3662f91644ab77cb666352778b3c23f8242f254cbe6bd52769d46375b2ec'
EDGES={'UA':(17551987,17554945),'UB':(17551987,17554559),'AD':(17555083,17558294),'BD':(17554700,17558294),'DE':(17558398,17560327),'BA':(17554700,17554945),'UD':(17551987,17558294)}
TOKEN=re.compile(r'(\d+)([MIDNSHP=X])')

def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(2**20),b''):h.update(b)
 return h.hexdigest()

def read_tsv(p):
 with Path(p).open(newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))

def write_tsv(p,rows):
 rows=list(rows)
 keys=list(dict.fromkeys(k for r in rows for k in r))
 with Path(p).open('w',newline='',encoding='utf-8') as f:
  w=csv.DictWriter(f,keys,delimiter='\t');w.writeheader();w.writerows(rows)

def js(p,data):Path(p).write_text(json.dumps(data,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def introns_from_cigar(pos,text):
 """Independent reference traversal; insertions/deletions/clips terminate anchors."""
 operations=[(int(n),op) for n,op in TOKEN.findall(text)]
 if ''.join(str(n)+op for n,op in operations)!=text:raise ValueError('Invalid CIGAR '+text)
 before=[]; running=0
 for n,op in operations:
  before.append(running); running=running+n if op in 'M=X' else 0
 after=[0]*len(operations); running=0
 for i in range(len(operations)-1,-1,-1):
  n,op=operations[i];after[i]=running;running=running+n if op in 'M=X' else 0
 reference=pos; answer=[]
 for i,(n,op) in enumerate(operations):
  if op=='N':answer.append((reference,reference+n-1,before[i],after[i]))
  if op in 'MDN=X':reference+=n
 return answer

def replay(path,edge_coordinates,chrom):

 evidence={(a,e):{'names':set(),'clusters':collections.defaultdict(set),'alignment_records':0,'cigar_signatures':set(),'sequence_signatures':set()} for a in [10,12] for e in edge_coordinates}
 by_intron={coord:edge for edge,coord in edge_coordinates.items()}; records=0; accepted_records=0; lengths=collections.Counter(); flags=collections.Counter()
 with gzip.open(path,'rt',encoding='utf-8') as f:
  for line in f:
   if line.startswith('@'):continue
   fields=line.rstrip('\r\n').split('\t');records+=1;flag=int(fields[1]); flags[flag]+=1
   if fields[9]!='*':lengths[len(fields[9])]+=1
   if fields[2]!=chrom or flag&(4|256|2048) or int(fields[4])<20 or 'NH:i:1' not in fields[11:]:continue
   accepted_records+=1; pos=int(fields[3]);reverse=bool(flag&16);name=fields[0]
   for first,last,left,right in introns_from_cigar(pos,fields[5]):
    edge=by_intron.get((first,last))
    if edge is None:continue
    for anchor in [10,12]:
     if left<anchor or right<anchor:continue
     r=evidence[anchor,edge];r['names'].add(name);r['clusters'][pos,reverse].add(name);r['alignment_records']+=1
     r['cigar_signatures'].add((pos,reverse,fields[5]));r['sequence_signatures'].add((fields[9],reverse))
 return evidence,{'path':str(path),'bytes':Path(path).stat().st_size,'sha256':sha(path),'alignment_records':records,'mapping_eligible_records':accepted_records,'read_lengths':dict(lengths),'flags':dict(flags)}

def validated_replay(mapped,edge_coordinates,chrom):
 """Missing/invalid source is undefined, never a zero-count measurement."""
 text=mapped.get('local_sam','').strip()
 if not text:return None,{'source_status':'missing_source','reason':'No local SAM path supplied'}
 path=Path(text);path=path if path.is_absolute() else CAL/path
 if not path.is_file():return None,{'path':str(path),'source_status':'missing_source','reason':'Local SAM file is unavailable'}
 expected=mapped.get('sha256') or mapped.get('local_sam_sha256');provenance={};prov=Path(str(path)+'.provenance.json')
 if prov.is_file():
  provenance=json.loads(prov.read_text(encoding='utf-8-sig'));expected=expected or provenance.get('output_sha256') or provenance.get('output_SAM_gzip_sha256')
 if not expected:return None,{'path':str(path),'source_status':'unvalidated_source','reason':'No expected SAM SHA256 in mapping or companion provenance'}
 actual=sha(path)
 if actual!=expected:return None,{'path':str(path),'source_status':'invalid_source_hash','expected_sha256':expected,'actual_sha256':actual}
 try:evidence,source=replay(path,edge_coordinates,chrom)
 except (gzip.BadGzipFile,EOFError,UnicodeDecodeError,ValueError,IndexError) as error:
  return None,{'path':str(path),'source_status':'invalid_SAM_or_gzip','sha256':actual,'reason':str(error)}
 if provenance.get('regional_alignment_records') is not None and source['alignment_records']!=int(provenance['regional_alignment_records']):
  return None,{**source,'source_status':'incomplete_record_count','expected_alignment_records':provenance['regional_alignment_records']}
 return evidence,{**source,'source_status':'validated','expected_sha256':expected,'companion_provenance_sha256':sha(prov) if prov.is_file() else None}

def missing_flank(donor,flank,first,second,status):
 r={'donor':donor,'flank':flank,'A_edge':first,'B_edge':second}
 for key in ['A_reads','B_reads','total_reads','A_starts','B_starts','summed_starts','raw_share','start_share','top_start_pair_share','raw_start_share_absdiff','anchor10_raw_share','anchor_share_absdiff','max_leave_one_start_share_change','pooled_POS_deletion_max_change_DIAGNOSTIC_ONLY','cross_branch_QNAME_overlap','same_POS_orientation_on_both_edges','QNAME_in_multiple_starts_within_edge']:r[key]=None
 for key in ['read_floor_pass','start_floor_pass','dominant_start_pass','raw_start_stability_pass','anchor_stability_pass','leave_one_start_pass','all_pass']:r[key]=False
 r['failed_components']='undefined_measurement';r['source_status']=status
 return r

def frac(a,b):return a/(a+b) if a+b else None
def diff(a,b):return abs(a-b) if a is not None and b is not None else None

def flank_components(donor,flank,first,second,evidence,gates):
 a,b=evidence[12,first],evidence[12,second];a10,b10=evidence[10,first],evidence[10,second]
 na,nb=len(a['names']),len(b['names']);total=na+nb;raw=frac(na,nb);start_share=frac(len(a['clusters']),len(b['clusters']));anchor_share=frac(len(a10['names']),len(b10['names']))
 clusters=[(edge,pos,rev,names) for edge,x in [(first,a),(second,b)] for (pos,rev),names in x['clusters'].items()]
 biggest=max((len(n) for e,p,r,n in clusters),default=0); leave=[]; exact_deletions=[]; invalid_deletion=False
 for edge,pos,reverse,names in clusters:
  altered_a=len(a['names']-names) if edge==first else na
  altered_b=len(b['names']-names) if edge==second else nb
  altered=frac(altered_a,altered_b)
  if altered is None:invalid_deletion=True
  else:exact_deletions.append(abs(Fraction(na,total)-Fraction(altered_a,altered_a+altered_b)))
  leave.append({'donor':donor,'flank':flank,'edge':edge,'pos1':pos,'reverse':reverse,'deleted_QNAMEs_in_edge':len(names),'share_after_deletion':altered,'absolute_share_change':diff(raw,altered)})
 maximum=max((r['absolute_share_change'] for r in leave if r['absolute_share_change'] is not None),default=None)
 if invalid_deletion:maximum=None

 pooled=[]
 for pos,rev in set(a['clusters'])|set(b['clusters']):
  da=a['clusters'].get((pos,rev),set());db=b['clusters'].get((pos,rev),set())
  altered=frac(len(a['names']-da),len(b['names']-db));pooled.append(diff(raw,altered))
 pooled_max=max((x for x in pooled if x is not None),default=None) if None not in pooled else None
 r={'donor':donor,'flank':flank,'A_edge':first,'B_edge':second,'A_reads':na,'B_reads':nb,'total_reads':total,'A_starts':len(a['clusters']),'B_starts':len(b['clusters']),'summed_starts':len(a['clusters'])+len(b['clusters']),'raw_share':raw,'start_share':start_share,'top_start_pair_share':biggest/total if total else None,'raw_start_share_absdiff':diff(raw,start_share),'anchor10_raw_share':anchor_share,'anchor_share_absdiff':diff(raw,anchor_share),'max_leave_one_start_share_change':maximum,'pooled_POS_deletion_max_change_DIAGNOSTIC_ONLY':pooled_max,'cross_branch_QNAME_overlap':len(a['names']&b['names']),'same_POS_orientation_on_both_edges':len(set(a['clusters'])&set(b['clusters'])),'QNAME_in_multiple_starts_within_edge':sum(sum(name in names for names in x['clusters'].values())>1 for x in [a,b] for name in x['names'])}
 rules=[('read_floor_pass','total_reads','read_floor',False),('start_floor_pass','summed_starts','summed_start_orientation_floor',False),('dominant_start_pass','top_start_pair_share','largest_start_share_of_pair_max',True),('raw_start_stability_pass','raw_start_share_absdiff','raw_start_share_absdiff_max',True),('anchor_stability_pass','anchor_share_absdiff','anchor12_10_share_absdiff_max',True),('leave_one_start_pass','max_leave_one_start_share_change','leave_one_start_deletion_share_abschange_max',True)]
 exact_raw=Fraction(na,total) if total else None
 start_total=len(a['clusters'])+len(b['clusters']);exact_start=Fraction(len(a['clusters']),start_total) if start_total else None
 anchor_total=len(a10['names'])+len(b10['names']);exact_anchor=Fraction(len(a10['names']),anchor_total) if anchor_total else None
 exact_values={'total_reads':Fraction(total),'summed_starts':Fraction(start_total),'top_start_pair_share':Fraction(biggest,total) if total else None,'raw_start_share_absdiff':abs(exact_raw-exact_start) if exact_raw is not None and exact_start is not None else None,'anchor_share_absdiff':abs(exact_raw-exact_anchor) if exact_raw is not None and exact_anchor is not None else None,'max_leave_one_start_share_change':max(exact_deletions) if exact_deletions and not invalid_deletion else None}
 boundary_differences=[]
 for output,key,threshold,upper in rules:
  value=exact_values[key];limit=Fraction(str(gates[threshold]));r[output]=value is not None and ((value<=limit) if upper else value>=limit)
  naive=r[key] is not None and ((r[key]<=gates[threshold]) if upper else r[key]>=gates[threshold])
  if naive!=r[output]:boundary_differences.append(output)
 r['float_roundoff_boundary_disagreement_DIAGNOSTIC_ONLY']=';'.join(boundary_differences)
 r['all_pass']=all(r[k] for k,v,t,u in rules)
 r['failed_components']=';'.join(k for k,v,t,u in rules if not r[k])
 return r,leave

def edge_rows(donor,event,evidence):
 rows=[]
 for (anchor,edge),x in evidence.items():
  names=x['names'];counts=[len(v) for v in x['clusters'].values()]
  rows.append({'donor':donor,'event_id':event,'edge':edge,'minimum_anchor':anchor,'unique_QNAME_fragments':len(names),'distinct_alignment_start_orientation':len(x['clusters']),'anchor_passing_alignment_records':x['alignment_records'],'distinct_start_orientation_CIGAR_signatures':len(x['cigar_signatures']),'distinct_sequence_orientation_signatures':len(x['sequence_signatures']),'top_start_fragment_share':max(counts)/len(names) if names else None})
 return rows

def compare_engine(our_rows,path):
 if not path.exists():return {'available':False,'path':str(path)}
 original={(r['donor'],r['event_id'],r['edge'],int(r['minimum_anchor'])):r for r in read_tsv(path)}
 comparisons=[]
 for r in our_rows:
  key=(r['donor'],r['event_id'],r['edge'],r['minimum_anchor']);other=original.get(key)
  if other is None:comparisons.append({'key':str(key),'field':'row_exists','match':False});continue
  for k in ['unique_QNAME_fragments','distinct_alignment_start_orientation','anchor_passing_alignment_records','distinct_start_orientation_CIGAR_signatures','distinct_sequence_orientation_signatures','top_start_fragment_share']:
   x=r[k]; y=float(other[k]) if other[k] else None;match=(x is None and y is None) or (x is not None and y is not None and abs(x-y)<1e-12)
   comparisons.append({'key':str(key),'field':k,'ours':x,'engine':y,'match':match})
 return {'available':True,'path':str(path),'sha256':sha(path),'comparisons':len(comparisons),'mismatches':sum(not r['match'] for r in comparisons),'details':comparisons}

def compare_gate_tables(flanks,controls,donors,flank_path,control_path,donor_path):
 """Compare independent frozen-rule components, retaining undefined-source semantics."""
 details=[];sources=[]
 flank_fields={'A_reads':'A_QNAME_fragments','B_reads':'B_QNAME_fragments','total_reads':'total_QNAME_fragments','A_starts':'A_edge_start_signatures','B_starts':'B_edge_start_signatures','summed_starts':'summed_start_orientation_signatures','raw_share':'raw_A_share','start_share':'start_collapsed_A_share_DIAGNOSTIC','anchor10_raw_share':'anchor10_A_share','top_start_pair_share':'largest_start_share_of_pair','raw_start_share_absdiff':'raw_start_share_absdiff','anchor_share_absdiff':'anchor12_10_share_absdiff','max_leave_one_start_share_change':'leave_one_start_deletion_max_abschange','read_floor_pass':'read_floor_pass','start_floor_pass':'summed_start_floor_pass','dominant_start_pass':'largest_start_share_pass','raw_start_stability_pass':'raw_start_share_shift_pass','anchor_stability_pass':'anchor12_10_share_shift_pass','leave_one_start_pass':'leave_one_start_share_change_pass','all_pass':'flank_guardrails_pass'}
 control_fields={'ingress_reads':'ingress_fragments','egress_reads':'egress_fragments','ingress_starts':'ingress_starts','egress_starts':'egress_starts','both_edges_adequate':'adequate_control'}
 donor_fields={'both_target_flanks_pass':'both_flanks_gate_pass','adequate_controls':'adequate_constitutive_controls','control_panel_pass':'controls_gate_pass'}
 specifications=[('flank',flanks,flank_path,['donor','flank'],['donor','flank'],flank_fields),('control',controls,control_path,['donor','control_id'],['donor','event_id'],control_fields),('donor',donors,donor_path,['donor'],['donor'],donor_fields)]
 for kind,our,path,our_keys,their_keys,mapping in specifications:
  if path is None or not Path(path).exists():sources.append({'kind':kind,'available':False,'path':str(path) if path else None});continue
  path=Path(path);source=read_tsv(path);indexed={tuple(r[k] for k in their_keys):r for r in source}
  if len(indexed)!=len(source):raise ValueError('Duplicate engine gate table keys: '+str(path))
  sources.append({'kind':kind,'available':True,'path':str(path),'sha256':sha(path)})
  for row in our:
   key=tuple(row[k] for k in our_keys);other=indexed.get(key)
   for a,b in mapping.items():
    value=row[a];raw=other.get(b) if other else None;missing=raw is None or raw==''
    unavailable=(row.get('source_status') not in [None,'validated']) if kind!='donor' else row.get('target_source_status')!='validated'
    if kind=='donor' and a in ['adequate_controls','control_panel_pass']:unavailable=row['controls_source_status']!='all_validated'
    if other is None:match=False;how='missing_engine_row'
    elif kind=='donor' and a=='adequate_controls' and unavailable and value is None and not missing and float(raw)==0:
     match=None;how='unavailable_control_panel_undefined_vs_zero_observed_not_numeric_comparison'
    elif value is None:match=missing;how='undefined_numeric'
    elif isinstance(value,bool):
     if missing and unavailable:match=True;how='both_source_unavailable_conservative_false_vs_undefined'
     else:match=not missing and str(raw).lower() in ['true','false'] and (str(raw).lower()=='true')==value;how='boolean'
    else:
     match=not missing and abs(float(raw)-value)<1e-12;how='numeric'
    details.append({'table':kind,'key':'|'.join(key),'our_field':a,'engine_field':b,'our_value':value,'engine_value':raw,'match':match,'comparison_kind':how})
 return {'source_tables':sources,'all_three_tables_available':all(r['available'] for r in sources),'comparisons':len(details),'comparable_fields':sum(r['match'] is not None for r in details),'not_comparable_unavailable_source_fields':sum(r['match'] is None for r in details),'agreements':sum(r['match'] is True for r in details),'mismatches':sum(r['match'] is False for r in details),'comparison_kind_counts':dict(collections.Counter(r['comparison_kind'] for r in details)),'details':details}

def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--profile-manifest',type=Path);parser.add_argument('--control-profile-manifest',type=Path);parser.add_argument('--engine-measurements',type=Path);parser.add_argument('--engine-flank-gates',type=Path);parser.add_argument('--engine-control-support',type=Path);parser.add_argument('--engine-donor-gates',type=Path);parser.add_argument('--label',default='pilot');parser.add_argument('--output-dir',type=Path,default=HERE);args=parser.parse_args()
 if not re.fullmatch(r'[A-Za-z0-9_]+',args.label):raise ValueError('Unsafe output label')
 output=args.output_dir.resolve()
 if not output.is_relative_to(CAL.resolve()):raise ValueError('Audit outputs must remain within the X: calibration folder')
 output.mkdir(parents=True,exist_ok=True)
 if sha(GATES)!=FROZEN_GATES or sha(CLARIFICATION)!=FROZEN_CLARIFICATION:raise RuntimeError('Frozen gate or clarification hash changed')
 if sha(CAL/'controls/selected_coordinates.tsv')!=FROZEN_COORDINATES:raise RuntimeError('Frozen control coordinates changed')
 engine_path=args.engine_measurements or CAL/'results/controls/junction_measurements.tsv'
 source_release_marker=engine_path.parent/'FINAL_MEASUREMENT_RELEASE.json' if args.label=='cohort' else None
 if source_release_marker is not None and not source_release_marker.is_file():raise RuntimeError('Cohort replay requires the closed FINAL_MEASUREMENT_RELEASE marker')
 release_sha=sha(source_release_marker) if source_release_marker else None
 acquisition_status_path=engine_path.parent/'donor_status40.tsv' if args.label=='cohort' else None
 acquisition_statuses={r['donor']:r['status'] for r in read_tsv(acquisition_status_path)} if acquisition_status_path and acquisition_status_path.is_file() else {}
 gates=json.loads(GATES.read_text());flank_rules=gates['per_flank_model_gate'];inputs=[];all_edges=[];flanks=[];deletions=[];control_rows=[]
 if args.profile_manifest:
  profiles=read_tsv(args.profile_manifest)
  if len({r['donor'] for r in profiles})!=len(profiles):raise ValueError('Duplicate donor profiles')
  if args.label=='cohort':
   planned={r['donor'] for r in read_tsv(CAL/'plans/COHORT_MEASUREMENT_SOURCES40.tsv')}
   if len(profiles)!=40 or {r['donor'] for r in profiles}!=planned:raise ValueError('Final cohort replay must retain exactly the frozen40 candidates')
 else:
  profiles=[{'donor':d,'local_sam':str(PILOT/'perturbation_metadata'/'bam_range_method'/'extractions'/f'{d}.chr8_17549000_17561000.sam.gz')} for d in calibration_donors()]
 for r in profiles:
  evidence,source=validated_replay(r,EDGES,'chr8');inputs.append({'donor':r['donor'],'event_id':'SLC7A2_A_B_event','manifest_declared_source_status':r.get('source_status'),'manifest_declared_available':bool(r.get('local_sam','').strip() or r.get('sha256','').strip()),**source})
  if evidence is not None:all_edges.extend(edge_rows(r['donor'],'SLC7A2_A_B_event',evidence))
  for label,first,second in [('ingress','UA','UB'),('egress','AD','BD')]:
   if evidence is None:row,leave=missing_flank(r['donor'],label,first,second,source['source_status']),[]
   else:row,leave=flank_components(r['donor'],label,first,second,evidence,flank_rules);row['source_status']='validated'
   flanks.append(row);deletions.extend(leave)
 frozen_controls={c['control_id']:c for c in read_tsv(CAL/'controls/selected_coordinates.tsv')}
 if args.control_profile_manifest:
  control_profiles=read_tsv(args.control_profile_manifest)
 elif args.profile_manifest:
  raise ValueError('Cohort audit requires the complete --control-profile-manifest')
 else:
  control_profiles=[{'donor':d,'event_id':cid,'local_sam':str(CAL/'data/control_windows'/d/(cid+'.sam.gz'))} for cid in frozen_controls for d in calibration_donors()]
 expected_pairs={(r['donor'],cid) for r in profiles for cid in frozen_controls}
 actual_pairs=[(r['donor'],r['event_id']) for r in control_profiles]
 if len(set(actual_pairs))!=len(actual_pairs) or set(actual_pairs)!=expected_pairs:raise ValueError('Control profile mapping must contain exactly every frozen control for every target donor')
 for mapped in control_profiles:
  c=frozen_controls[mapped['event_id']];donor=mapped['donor']
  coord={edge:tuple(int(c[edge+'_intron_'+bound+'1']) for bound in ['start','end']) for edge in ['ingress','egress']}
  evidence,source=validated_replay(mapped,coord,c['chrom']);inputs.append({'donor':donor,'event_id':c['control_id'],'manifest_declared_source_status':mapped.get('source_status'),'manifest_declared_available':bool(mapped.get('local_sam','').strip() or mapped.get('sha256','').strip()),**source})
  if evidence is not None:all_edges.extend(edge_rows(donor,c['control_id'],evidence))
  row={'donor':donor,'control_id':c['control_id'],'gene_name':c['gene_name'],'source_status':source['source_status']}
  for edge in ['ingress','egress']:
   x=evidence[12,edge] if evidence is not None else None;row[edge+'_reads']=len(x['names']) if x is not None else None;row[edge+'_starts']=len(x['clusters']) if x is not None else None
   row[edge+'_adequate']=x is not None and row[edge+'_reads']>=gates['controls']['each_edge_read_floor'] and row[edge+'_starts']>=gates['controls']['each_edge_start_floor']
  row['both_edges_adequate']=row['ingress_adequate'] and row['egress_adequate'];control_rows.append(row)
 comparison=compare_engine(all_edges,engine_path)
 planned_comparisons=6*(2*len(EDGES)*len(profiles)+4*len(control_profiles))
 all_sources_validated=all(r['source_status']=='validated' for r in inputs)
 replay_complete=all_sources_validated and comparison.get('available',False) and comparison.get('comparisons')==planned_comparisons and comparison.get('mismatches')==0
 write_tsv(output/f'{args.label}_flank_gate_components.tsv',flanks)
 write_tsv(output/f'{args.label}_leave_one_start_deletions.tsv',deletions)
 write_tsv(output/f'{args.label}_independent_junction_measurements.tsv',all_edges)
 if control_rows:write_tsv(output/f'{args.label}_control_adequacy.tsv',control_rows)
 by_donor=[]
 for donor in sorted({r['donor'] for r in flanks}):
  rows=[r for r in flanks if r['donor']==donor];controls=[r for r in control_rows if r['donor']==donor]
  available=sum(r['source_status']=='validated' for r in controls)
  control_status='all_validated' if available==len(frozen_controls) else ('partially_unavailable' if available else 'unavailable')
  by_donor.append({'donor':donor,'target_source_status':rows[0]['source_status'],'both_target_flanks_pass':all(r['all_pass'] for r in rows),'target_flanks_passed':sum(r['all_pass'] for r in rows) if rows[0]['source_status']=='validated' else None,'validated_controls':available,'controls_available_count':available,'controls_expected_count':len(frozen_controls),'controls_source_status':control_status,'adequate_controls':sum(r['both_edges_adequate'] for r in controls) if available else None,'control_panel_pass':sum(r['both_edges_adequate'] for r in controls)>=gates['controls']['min_adequate_per_donor'] if controls else None,'cohort_profile_acquisition_status':acquisition_statuses.get(donor)})
 write_tsv(output/f'{args.label}_donor_gate_summary.tsv',by_donor)
 cohort_engine_folder=engine_path.parent if args.label=='cohort' else None
 default=lambda supplied,filename:supplied or (cohort_engine_folder/filename if cohort_engine_folder else None)
 gate_comparison=compare_gate_tables(flanks,control_rows,by_donor,default(args.engine_flank_gates,'per_flank_gate_components.tsv'),default(args.engine_control_support,'control_support.tsv'),default(args.engine_donor_gates,'donor_gate_summary.tsv'))
 if gate_comparison['details']:write_tsv(output/f'{args.label}_frozen_rule_agreement.tsv',gate_comparison['details'])
 js(output/f'{args.label}_frozen_rule_agreement.json',gate_comparison)
 js(output/f'{args.label}_engine_comparison.json',comparison)
 report={'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'script_sha256':sha(__file__),'frozen_gates_sha256':FROZEN_GATES,'frozen_start_clarification_sha256':FROZEN_CLARIFICATION,'inputs':inputs,'source_status_counts':dict(collections.Counter(r['source_status'] for r in inputs)),'profile_manifest':str(args.profile_manifest) if args.profile_manifest else None,'profile_manifest_sha256':sha(args.profile_manifest) if args.profile_manifest else None,'control_profile_manifest':str(args.control_profile_manifest) if args.control_profile_manifest else None,'control_profile_manifest_sha256':sha(args.control_profile_manifest) if args.control_profile_manifest else None,'control_coordinates_sha256':sha(CAL/'controls/selected_coordinates.tsv'),'engine_measurement_comparisons':{k:v for k,v in comparison.items() if k!='details'},'donors':by_donor,'AA_values_or_clinical_groups_read':False,'models_fitted':False,'source_modules_imported':False,'guardrails_are_not_validated_molecular_precision':True}
 report.update({'all_sources_validated':all_sources_validated,'planned_numerical_comparisons':planned_comparisons,'all_planned_windows_numerically_replayed_and_agree':replay_complete})
 available_validated=all((r['source_status']=='validated') if r['manifest_declared_available'] else (r['source_status']=='missing_source') for r in inputs)
 report.update({'manifest_declared_available_windows':sum(r['manifest_declared_available'] for r in inputs),'manifest_declared_missing_windows':sum(not r['manifest_declared_available'] for r in inputs),'all_available_sources_validated':available_validated,'available_numerical_comparisons_expected':6*len(all_edges),'all_available_windows_numerically_replayed_and_agree':available_validated and comparison.get('available',False) and comparison.get('comparisons')==6*len(all_edges) and comparison.get('mismatches')==0,'cohort_source_release_marker':str(source_release_marker) if source_release_marker else None,'cohort_source_release_marker_sha256':release_sha,'cohort_acquisition_status_table_sha256':sha(acquisition_status_path) if acquisition_status_path and acquisition_status_path.is_file() else None})
 report['cohort_profile_acquisition_status_counts']=dict(collections.Counter(r['cohort_profile_acquisition_status'] for r in by_donor if r['cohort_profile_acquisition_status'] is not None))
 if source_release_marker and sha(source_release_marker)!=release_sha:raise RuntimeError('Closed cohort release marker changed during replay')
 report['frozen_rule_agreement']={k:v for k,v in gate_comparison.items() if k!='details'}
 js(output/f'{args.label}_gate_audit.json',report)
 valid_targets=sum(r['event_id']=='SLC7A2_A_B_event' and r['source_status']=='validated' for r in inputs);valid_control_windows=sum(r['event_id']!='SLC7A2_A_B_event' and r['source_status']=='validated' for r in inputs)
 lines=['# Independent technical gate audit','',f"Retained all{len(profiles)} candidate donor profiles. Replayed {valid_targets} available target SAMs and {valid_control_windows} control SAM windows with an independent CIGAR parser; absent or invalid sources remain undefined. No engine/pilot modules imported, no AA values or clinical groups read, and no models fitted.",'',f"Frozen gates SHA256: {FROZEN_GATES}. Start clarification SHA256: {FROZEN_CLARIFICATION}.",'','Start clusters are donor/event/edge/POS/orientation with unique QNAMEs within the edge. The paired denominator and start-diversity count sum the two prescribed edges. A leave-one-start deletion removes the cluster QNAMEs from that edge only. Shared POS/orientation across alternative paths is retained separately. Pooled-POS deletion is labelled diagnostic only.','', '|Donor|Flank|Reads|Starts|Raw A share|Start A share|Largest cluster / pair|Anchor change|Largest deletion change|Pass|Failed components|','|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|']
 def fmt(v):return f'{v:.4f}' if v is not None else 'undefined'
 for r in flanks:lines.append('|'+ '|'.join([r['donor'],r['flank'],str(r['total_reads']),str(r['summed_starts']),fmt(r['raw_share']),fmt(r['start_share']),fmt(r['top_start_pair_share']),fmt(r['anchor_share_absdiff']),fmt(r['max_leave_one_start_share_change']),str(r['all_pass']),r['failed_components']])+'|')
 lines+=['',f"Known measured both-flank passes: {sum(r['both_target_flanks_pass'] for r in by_donor)}. Target SAMs are available for {valid_targets}/{len(by_donor)} candidates; unavailable targets are unknown, not observed failures."]
 if control_rows:lines+=['', 'Control adequacy uses >=40 reads and >=10 edge-specific starts at each of the two control edges; >=8 frozen controls are required per library. '+ '; '.join(r['donor']+': '+(str(r['adequate_controls']) if r['adequate_controls'] is not None else 'undefined')+'/12' for r in by_donor)+'.']
 if comparison.get('available'):lines+=['',f"Independent raw-SAM replay versus engine: {comparison['comparisons']} numerical comparisons, {comparison['mismatches']} mismatches."]
 if gate_comparison['all_three_tables_available']:lines+=['',f"Rule/status table comparison: {gate_comparison['comparable_fields']} comparable fields, {gate_comparison['mismatches']} mismatches; {gate_comparison['not_comparable_unavailable_source_fields']} unavailable-source fields are explicitly not treated as numerical comparisons."]
 lines+=['', 'These thresholds are frozen analyst guardrails, not validated molecular precision or a power calculation. Start collapse is a technical sensitivity rather than molecule counting. A failure holds the planned two-flank association model; it does not establish absence of biology. No threshold or control membership was changed.']
 (output/f'{args.label.upper()}_GATE_AUDIT.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
 print(json.dumps({'libraries':len(profiles),'both_flank_passes':sum(r['both_target_flanks_pass'] for r in by_donor),'engine_comparisons':comparison.get('comparisons'),'engine_mismatches':comparison.get('mismatches'),'outputs':str(output)}),flush=True)

if __name__=='__main__':main()
