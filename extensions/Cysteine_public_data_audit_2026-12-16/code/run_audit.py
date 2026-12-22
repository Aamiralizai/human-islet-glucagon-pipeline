"""Offline source validation and reproducible eligibility report; no associations."""
import sys
sys.dont_write_bytecode=True
from audit_sources import BASE,sha,guard
import json,csv,argparse,re,xml.etree.ElementTree as ET

def load(name):return json.loads((BASE/'sources'/name).read_text(encoding='utf-8'))
def dump(path,value):path.write_text(json.dumps(value,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
def tsv(path,rows):
 with path.open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)

def audit():
 log=[json.loads(s) for s in (BASE/'qa/retrieval.jsonl').read_text().splitlines()]
 assert len({r['name'] for r in log})==len(log)
 snapshots=[]
 for r in log:
  p=BASE/'sources'/r['name']
  if 'error' not in r:
   assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],r['name']
   magic=p.read_bytes()[:10]
   kind='PDF' if magic.startswith(b'%PDF-') else 'ZIP_OR_OFFICE' if magic.startswith(b'PK') else 'TEXT_OR_METADATA_RESPONSE'
   snapshots.append({'name':r['name'],'HTTP_status':r['status'],'bytes':r['bytes'],
                     'payload_kind':kind,'source_url':r['url'],'sha256':r['sha256']})
 assert len(snapshots)==len(list((BASE/'sources').iterdir())), 'Unlogged payload or lost log'
 ep=load('epmc_metadata.json')['resultList']['result'][0]
 cr=load('crossref_metadata.json')['message']
 oa=load('openalex_metadata.json')
 assert ep['id']=='42965866' and ep['doi']=='10.1016/j.celrep.2026.118220'
 assert cr['DOI'].lower()==ep['doi'] and oa['doi'].lower().endswith(ep['doi'])
 api=ET.parse(BASE/'sources/elsevier_public_api.xml').getroot()
 local=lambda e:e.tag.rsplit('}',1)[-1]
 assert [e.text for e in api.iter() if local(e)=='openaccessArticle']==['true']
 fulltext_present=any(local(e) in ('originalText','rawtext') for e in api.iter())
 assert not fulltext_present
 dc1=load('datacite_related_doi.json');dc2=load('datacite_exact_title.json');ze=load('zenodo_exact_title.json')
 assert dc1['meta']['total']==0 and dc2['meta']['total']==0 and ze['hits']['total']==0
 geo=load('geo_six_hit_summaries.json')['result'];assert len(geo['uids'])==6
 hits=[{'uid':uid,'accession':geo[uid].get('accession',''),'title':geo[uid].get('title',''),
        'linked_PMIDs':','.join(geo[uid].get('pubmedids',[])),
        'assessment':'No verified connection to target article; broad numeric/phrase search false hit'} for uid in geo['uids']]
 assert all('42965866' not in r['linked_PMIDs'] for r in hits)
 assert not ET.parse(BASE/'sources/pubmed_geo_links.xml').getroot().findall('.//LinkSetDb')
 related=[]
 for accession in ('GSE307815','GSE307751'):
  text=(BASE/'sources'/(accession+'_series.txt')).read_text(encoding='utf-8')
  title=re.search(r'^!Series_title = (.+)$',text,re.M).group(1).strip()
  assert 'MYT1' in title and 'ST18' in title
  related.append({'accession':accession,'verified_title':title,'target_study_match':False,
                  'interpretation':'Different beta-cell MYT1/ST18 study; not a cysteine dataset'})
 out=BASE/'results';out.mkdir(exist_ok=True)
 tsv(out/'source_payload_inventory.tsv',snapshots);tsv(out/'geo_six_hit_review.tsv',hits);tsv(out/'excluded_neighbor_accessions.tsv',related)
 criteria=[
  ('Article identity','VERIFIED','DOI/PMID/title agree across publisher API, Crossref, Europe PMC and OpenAlex'),
  ('Open-access publication status','VERIFIED_PUBLISHER_METADATA','Publisher marks full OA and CC-BY-NC; older Europe PMC subscription flag is not treated as authoritative paywall evidence'),
  ('Full article body','NOT_RETRIEVED','Public API200 is metadata only; FULL view401; article403; normal browser runtime unavailable'),
  ('Supplement and numeric source files','UNRESOLVED_ACCESS','Conventional mmc1.pdf/mmc2.xlsx probes returned403 HTML; their existence/actual filenames are not established'),
  ('Human experimental context','ABSTRACT_LEVEL_ONLY','Human and mouse islet cysteine-depletion/restoration context; this is not itself clinical AA-mixture replication'),
  ('Human donor count and measurement linkage','NOT_VERIFIED','No donor-resolved numerical source file retrieved; donor count remains unknown, not zero'),
  ('HbA1c and age/sex/BMI linkage','NOT_VERIFIED','No usable linked clinical table retrieved'),
  ('Compatible untreated basal/AA/KCl protocol and units','NOT_VERIFIED','Exact mixture, concentrations, timing, baseline, KCl and units cannot be established from metadata/abstract'),
  ('Independence from HPAP/r4','NOT_ASSESSABLE','No public donor identifiers available for crosswalk'),
  ('Repository lookup','NO_MATCH_IN_BOUNDED_QUERIES','DataCite related DOI/title and Zenodo exact phrase0; no PMID-to-GEO link; six broad GEO hits do not establish a target dataset')]
 tsv(out/'eligibility_matrix.tsv',[dict(criterion=a,status=b,evidence=c) for a,b,c in criteria])
 decision={'status':'NO_GO_NOW_SOURCE_ACCESS_UNRESOLVED','article_doi':ep['doi'],
  'study_eligibility':'UNDETERMINED_WITHOUT_SOURCE_FILES','absence_of_public_data_established':False,
  'new_association_run':False,'eligible_donor_count':None,'human_source_numerical_files_retrieved':0,
  'source_HTTP_snapshots':len(snapshots),'total_retrieved_bytes':sum(r['bytes'] for r in snapshots),
  'repository_results':{'DataCite_related_DOI':0,'DataCite_title_phrase':0,'Zenodo_title_phrase':0,
                        'GEO_broad_query_hits':6,'GEO_target_link_verified':False},
  'non_target_GEO_accessions':[r['accession'] for r in related],
  'r4_edited':False,'conclusion':'No defensible clinical validation or new human redox association can be fitted from the retrieved material. The dataset is unverified, not proven absent. The publication supplies prior biological context, not a new project result.',
  'recommendation':'Keep r4 unchanged. Proceed toward submission using its supported physiological claims; keep the external-validation gap explicit. Reopen this specific lead only when the article/supplement/numeric files become accessible and pass donor/endpoint/clinical-linkage gates.'}
 dump(out/'AUDIT_DECISION.json',decision)
 dump(BASE/'qa/SOURCE_QA.json',{'status':'PASS_RETAINED_SOURCE_INTEGRITY_AND_IDENTITY_CHECKS',
  'payloads_checked':len(snapshots),'no_valid_PDF_or_workbook_retrieved':all(r['payload_kind']=='TEXT_OR_METADATA_RESPONSE' for r in snapshots),
  'HTTP200_metadata_not_misclassified_as_fulltext':True,'six_GEO_hits_reviewed':True,
  'neighbor_GEO_misattribution_excluded':True,'new_associations_fitted':0,'code_sha256':sha(__file__)})
 matrix='\n'.join('| '+a+' | '+b+' | '+c+' |' for a,b,c in criteria)
 report=f'''# Cysteine/redox public-data audit

16 December 2026. **Decision: no-go for a new analysis now; source access remains unresolved.** No donor-level human numerical dataset was verified. This does not establish that public source data do not exist, or that the full study fails the clinical criteria. No association was fitted, and r4 was not revised.

## What this check established

The target is [Behera et al., Cell Reports2026](https://doi.org/10.1016/j.celrep.2026.118220), [PMID42965866](https://pubmed.ncbi.nlm.nih.gov/42965866/). The indexed abstract describes cysteine withdrawal/restoration experiments involving human and mouse islets and links cysteine to electrical control of secretion. That experimental context does not itself replicate the donor-level untreated AA-response/HbA1c relationship in r4. Full protocols, human sample sizes and linkage to clinical variables remain unverified.

Publisher XML confirms an open-access article and CC-BY-NC licence. Crossref and OpenAlex support that classification. Europe PMC currently labels its sole DOI link subscription-required and has no PMC copy; that discrepancy is recorded as metadata discordance. It is not evidence that this article actually requires payment.

The ordinary publisher article request returned403. The public Elsevier API returned200 but only article metadata; requesting its FULL view returned401. Conventional supplement probes returned403 HTML, not a PDF or spreadsheet. These probes do not establish actual supplement filenames. Both the in-app browser tool and its local runtime fallback failed with a missing-kernel-assets path error before a page could be opened. No credentials, CAPTCHA or access-control bypass was used. No author was contacted.

The audit retained {len(snapshots)} HTTP response snapshots ({decision['total_retrieved_bytes']:,}bytes), with URLs, status, timestamps and SHA256 in `qa/retrieval.jsonl`. Files with attempted .pdf/.xlsx names are failed HTTP response bodies and must not be opened or cited as recovered documents. No valid PDF was available for page/legend/donor-table review; no layout or complete-supplement audit is claimed.

## Eligibility evidence

| Criterion | Status | Evidence |
|---|---|---|
{matrix}

## Repository and source-scoping checks

The saved DataCite exact related-DOI and title-phrase queries each returned0, and the Zenodo exact-title phrase returned0. The broad GEO query expanded the title phrase and numeric article identifier, yielding six hits: old haplotyping series, two array platforms and two samples. Their saved summaries do not establish a connection to the cysteine paper. The explicit PubMed-to-GEO link request returned no dataset link. These bounded index checks cannot rule out differently named, unindexed or publisher-only source files.

GSE307815 and GSE307751 appear near this article in flattened IIDP/search output. Their actual public GEO records identify MYT1/ST18 beta-cell/insulin experiments. They are **not verified cysteine-study accessions** and were excluded. Search snippets spanning neighboring records must not be used to attach unrelated RNA data to this article. See `results/excluded_neighbor_accessions.tsv` and the saved GEO Series records.

## Consequence for the project

There is no new clinical validation, biological null result or new redox mechanism from this audit. It neither overturns nor independently confirms r4. Reanalysing another pathway score in HPAP would be a separate exploratory question and would not solve this missing-data problem.

The practical recommendation is to retain r4's supported physiological association and its stated limitations, keep the uncertain molecular pilots separate, and move toward submission. The outstanding cysteine lead stays explicitly **unresolved**. Reopen it only if accessible full article/supplement/source numbers establish donor identity, compatible measurements, clinical linkage and an adequate independent sample. The current material does not justify a mechanistically stronger r5.

## Reproduction and preserved files

Run `python code/run_audit.py --rebuild` to regenerate the tables/report from retained responses; this makes no network request and fits no model. `python code/run_audit.py --verify` checks the final manifest and cached-source hashes. `code/audit_sources.py` implements bounded ordinary-HTTPS source retrieval and the r4 content guard. All persistent data, scratch and caches are in this folder on X:. Retrieval failures remain archived. See `PLAN.md`, `results/AUDIT_DECISION.json`, `results/eligibility_matrix.tsv` and the initial/final r4 protection checks in `qa/`.
'''
 (BASE/'AUDIT_REPORT.md').write_text(report,encoding='utf-8')
 print(json.dumps(decision,indent=2))

def verify():
 j=json.loads((BASE/'OUTPUT_MANIFEST.json').read_text());assert len(j['files'])==j['file_count']
 for r in j['files']:
  p=(BASE/r['path']).resolve();assert p.is_relative_to(BASE.resolve())
  assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],str(p)
 print(json.dumps({'status':'PASS_RELEASE_HASHES','files':len(j['files'])}))

if __name__=='__main__':
 ap=argparse.ArgumentParser();g=ap.add_mutually_exclusive_group(required=True);g.add_argument('--rebuild',action='store_true');g.add_argument('--verify',action='store_true');a=ap.parse_args()
 audit() if a.rebuild else verify()
