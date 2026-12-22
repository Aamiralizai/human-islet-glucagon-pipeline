from pathlib import Path
from datetime import datetime,timezone
import hashlib,json
import pandas as pd
import analyse_programme as a

BASE=Path(__file__).resolve().parents[1];OUT=BASE/'results'
note=BASE/'plans/Posthoc_QA_sensitivities.txt'
lock=dict(recorded_utc=datetime.now(timezone.utc).isoformat(),
          plan_sha256=hashlib.sha256(note.read_bytes()).hexdigest(),
          status='Post-hoc QA; primary result already known; original test unchanged')
rows=[]
r,*_=a.model(a.P[a.P.age>=18],'log_aa_increment',a.COV,'POST-HOC: adults aged18 or older')
rows.append(r)
S=pd.read_csv(OUT/'frozen_human_programme.tsv',sep='\t')
low=S[S.orthology_confidence.eq(0)]
assert low.human_symbol.tolist()==['MGARP']
C=pd.read_csv(BASE/'hpap_preflight/alpha_donor_raw_count_sums.csv.gz',index_col=0)
background=pd.read_csv(OUT/'frozen_score_background.tsv',sep='\t').gene
rank=C.div(C.sum(axis=0),axis=1).loc[background].rank(axis=0,method='average')/len(background)
kept=S[S.orthology_confidence.eq(1)]
raw=rank.loc[kept.loc[kept.arm=='up','matched_hpap_gene']].mean(axis=0)-rank.loc[kept.loc[kept.arm=='down','matched_hpap_gene']].mean(axis=0)
cal=a.gate['score_scaling'];data=a.P.copy()
data['confidence1_programme_z']=(raw.reindex(data.index)-cal['rank_score_mean'])/cal['rank_score_SD']
r,*_=a.model(data,'log_aa_increment',a.COV,'POST-HOC: omit MGARP confidence-zero orthologue',term='confidence1_programme_z')
rows.append(r)
pd.DataFrame(rows).to_csv(OUT/'posthoc_QA_sensitivities.tsv',sep='\t',index=False)
lock['results']=rows
(BASE/'qa/posthoc_QA_sensitivities.json').write_text(json.dumps(lock,indent=2)+'\n')
print(pd.DataFrame(rows)[['analysis','n','beta','ci_low','ci_high','p']].to_string(index=False))
