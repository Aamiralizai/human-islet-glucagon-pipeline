"""Rebuild/check phase metadata using explicit non-functional column selection."""
import sys
sys.dont_write_bytecode = True
from phase_guard import BASE, ROOT, sha
import argparse, json
from pathlib import Path
import pandas as pd

FEATURE_SHA = '88501d8fa3d14759f2296295cb8cfd42ab6c86ea3ff833c27a9c4026f3f7ea40'
TRACK_SHA = '951d9a78b306d7bbcfd4e9c3b33ed47818ffb60886dc1c1527c92d6f2f7a4188'
TRACK_COLS = ['donor','cell_type','assay','prep_id','signal','modification','url']
META_COLS = ['donor','rrid','group','age','sex','bmi','hba1c','viability',
             'cold_ischemia_h','isolation_year','alpha_frac_hist','beta_frac_hist','delta_frac_hist']

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output', help='Fresh output directory inside this phase; omit to check saved metadata')
    args = ap.parse_args()
    source = ROOT/'Methylation_purity_coverage_pilot_2026-12-16/source_purity/tables/adult_paired_candidate_tracks.tsv'
    features = ROOT/'Submission_revision_r4_2026-11-24/release/retained_analyses/tables/primary_donor_whitelist.tsv'
    assert sha(source) == TRACK_SHA and sha(features) == FEATURE_SHA
    tracks = pd.read_csv(source, sep='\t', usecols=TRACK_COLS)[TRACK_COLS]
    donors = set(tracks.donor)
    clinical = pd.read_csv(features, sep='\t', usecols=META_COLS)[META_COLS]
    clinical = clinical.loc[clinical.donor.isin(donors)].copy()
    assert len(tracks) == 152 and tracks.url.nunique() == 152
    assert len(clinical) == 38 and clinical.donor.nunique() == 38 and set(clinical.donor) == donors
    expected = [('track_manifest.tsv', tracks), ('clinical_metadata.tsv', clinical)]
    if args.output:
        out = (BASE/args.output).resolve()
        assert out.is_relative_to(BASE.resolve()) and not out.exists(), 'Fresh phase output required'
        out.mkdir(parents=True)
        for name, frame in expected: frame.to_csv(out/name, sep='\t', index=False, lineterminator='\n')
    else:
        for name, frame in expected:
            saved = pd.read_csv(BASE/'data'/name, sep='\t')
            pd.testing.assert_frame_equal(frame.reset_index(drop=True), saved.reset_index(drop=True),
                                          check_exact=False, rtol=1e-14, atol=1e-14)
    report = {'status':'PASS','tracks':152,'donors':38,'functional_columns_selected':False,
              'selected_columns':{'tracks':TRACK_COLS,'clinical':META_COLS},
              'sources':{str(source):TRACK_SHA,str(features):FEATURE_SHA},
              'code_sha256':sha(__file__)}
    if args.output: (out/'METADATA_QA.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    else: (BASE/'qa/METADATA_REPLAY_QA.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(report,indent=2))

if __name__ == '__main__': main()
