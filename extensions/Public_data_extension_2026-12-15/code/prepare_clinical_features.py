"""Validate and freeze the existing r4 donor features without changing sources."""
from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd
import statsmodels.api as sm

BASE=Path(__file__).resolve().parents[1]
PROJECT=BASE.parent
SOURCE=PROJECT/'Submission_revision_r4_2026-11-24/release/retained_analyses/evidence/donor_features_and_manifest.tsv'
F=pd.read_csv(SOURCE,sep='\t')
assert F.donor.is_unique
primary=F.loc[F.primary_eligible.astype(str).str.lower().eq('true')].copy()
assert len(primary)==112
assert primary.group.value_counts().to_dict()=={'control':69,'T2D':43}
cov=['hba1c','age','male','bmi','isolation_year']
assert primary[cov+['log_aa_increment']].notna().all().all()
assert np.allclose(primary.log_aa_increment,primary.log_AA-primary.log_basal)
assert np.allclose(primary.log_kcl_increment,primary.log_KCl-primary.log_wash)
assert np.allclose(primary.log_aa_minus_kcl,primary.log_aa_increment-primary.log_kcl_increment)
fit=sm.OLS(primary.log_aa_increment,sm.add_constant(primary[cov])).fit(cov_type='HC3')
expected=dict(beta=-0.057,ci_low=-0.098,ci_high=-0.017,p=.0058)
lo,hi=fit.conf_int().loc['hba1c'];scale=10/10.929
observed=dict(beta=float(fit.params.hba1c*scale),ci_low=float(lo*scale),
              ci_high=float(hi*scale),p=float(fit.pvalues.hba1c))
assert round(observed['beta'],3)==expected['beta']
assert round(observed['ci_low'],3)==expected['ci_low']
assert round(observed['ci_high'],3)==expected['ci_high']
assert round(observed['p'],4)==expected['p']
keep=['donor','group','hba1c','age','male','bmi','isolation_year','log_aa_increment',
      'raw_aa_increment','log_kcl_increment','log_aa_minus_kcl','canonical_aa']
dest=BASE/'results/frozen_primary_clinical.tsv'
primary[keep].to_csv(dest,sep='\t',index=False)
record=dict(source=str(SOURCE),source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
            n=len(primary),groups=primary.group.value_counts().to_dict(),
            reproduced_primary_r4=observed,expected_rounded_r4=expected,
            outcome_definition='mean log(glucagon+2) AA14-43 minus basal1-12',
            clinical_metadata='Unmodified frozen r4 covariates; isolation-year convention retained',
            output_sha256=hashlib.sha256(dest.read_bytes()).hexdigest())
(BASE/'qa/clinical_source_verification.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf-8')
print(json.dumps(record,indent=2))
