"""Build the factual physiology report/status from saved results; fit no models."""
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parents[1]
REPORT = BASE / 'Public_physiology_report_2026-12-15.txt'
STATUS = BASE / 'Analysis_status.json'
DATE = '15 December 2026, Asia/Shanghai'


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for piece in iter(lambda: stream.read(1024*1024), b''):
            digest.update(piece)
    return digest.hexdigest()


def number(value, digits=6):
    return f'{float(value):.{digits}g}'


def model_string(row, unit):
    return (f"n={int(row['n'])}; beta={number(row['beta'])} {unit}; "
            f"95% CI [{number(row['ci_low'])}, {number(row['ci_high'])}]; "
            f"p={number(row['p'])}")


def model_dict(row):
    keep = ['model_id','analysis','outcome','term','method','n','parameters','rank',
            'residual_df','beta','se','ci_low','ci_high','p','terms','family',
            'p_Holm_two_primaries','q_BH_two_secondaries']
    result = {}
    for key in keep:
        value = row.get(key)
        if value is None or pd.isna(value):
            continue
        if isinstance(value, np.generic):
            value = value.item()
        result[key] = value
    return result


def full_model_table(models):
    lines = ['All locked models (coefficients retain each model\'s own outcome units):',
             'model_id\tn\tbeta\tCI_low\tCI_high\tp\tmethod']
    for _, row in models.iterrows():
        lines.append('\t'.join([row.model_id,str(int(row.n)),number(row.beta),
                                number(row.ci_low),number(row.ci_high),number(row.p),str(row.method)]))
    return '\n'.join(lines)


def build():
    models = pd.read_csv(BASE/'results/all_models_with_multiplicity.tsv',sep='\t')
    if len(models) != 31 or not models.model_id.is_unique:
        raise ValueError('The fixed31-model result table is missing, duplicated or incomplete.')
    indexed = models.set_index('model_id',drop=False)
    get = lambda key: indexed.loc[key]
    a1 = get('A1_PRIMARY_HPAP')
    external = get('A1_EXTERNAL_HIPP')
    nonlinear = get('A1_SECONDARY_KCL_NONLINEAR')
    external_kcl = get('A1_EXTERNAL_KCL_LINEAR_HIPP')
    a2 = get('A2_PRIMARY_CONDITIONAL')
    interaction = get('A2_SECONDARY_HB_CA_INTERACTION')
    no_ca = get('A2_SENS_SAME_COHORT_NO_CA')
    absolute = get('A2_SENS_ABSOLUTE_SAME_CELL')
    three = get('A2_SENS_AT_LEAST_THREE_CELLS')
    transformed = get('A2_SENS_ASINH')
    robust = get('A2_SENS_HUBER_H1')
    curved_ca = get('A2_SENS_NONLINEAR_CA')
    summary1 = read_json(BASE/'results/analysis1/analysis_summary.json')
    summary2 = read_json(BASE/'results/analysis2/summary.json')
    coverage = read_json(BASE/'results/analysis2/coverage_audit.json')
    qa_path = BASE/'independent_review/Independent_numerical_verification.json'
    qa = read_json(qa_path)
    if not qa['passed'] or qa['models_independently_reconstructed'] != 31:
        raise ValueError('Independent numerical verification has not passed all31 models.')
    for name, rec in qa['numerically_verified_input_output_hashes'].items():
        if sha(BASE/name) != rec['sha256']:
            raise ValueError('A numerically verified file changed: '+name)
    protected_checks = [item for item in qa['checks'] if item['check']=='All132 protected r4 files unchanged']
    if not protected_checks or not all(item['passed'] for item in protected_checks):
        raise ValueError('The protected r4 integrity checks did not pass.')
    counts = summary2['source_and_eligibility_counts']
    old, current, excluded = coverage['cohorts']
    d1, d2 = summary1['primary_diagnostics'], summary2['diagnostics']
    report = f'''Public physiological analyses 1 and 2
{DATE}

These analyses add a carefully qualified human physiological association, but they do not establish a new mechanism or a reproducible stimulus-specific deficit. Analysis1 did not support a differential HbA1c association between IBMX and KCl output or the proposed nonlinear KCl reserve profile. Analysis2 found a negative native-scale, calcium-conditioned exocytosis association in65 donors; its scale and cell-coverage sensitivities remain uncertain. The original r4 manuscript, references and submission files remain unchanged. No r5 or revised submission claim is created here.

The most defensible interpretation is a conditional association within a calcium-complete subset of an already used functional resource. It is not evidence that calcium adjustment reveals a previously hidden downstream lesion: the same65-donor model without calcium is already negative. It is not independent replication of intact-islet amino-acid secretion, and it does not supersede the earlier inconclusive77-donor r4 result.

The work used a local, time-stamped exploratory plan, frozen before these new fits at2026-12-15T03:14:12UTC. Its SHA256 is75b188dac49e3ed179ec2a8480595d9ff4d6e1b0cbe47337e199a35b298a0ce6. Prior project findings and publications were already known. Workflows57-59 had examined legacy capacity, window profiles and a6.5% HbA1c threshold, so this is not prospective public preregistration or an independent hypothesis discovery. The new analyses use the fixed raw-data estimands rather than legacy GLS donor effects.

Analysis1: relative IBMX and KCl glucagon output

The primary HPAP cohort contains{int(a1.n)} adults from the frozen r4 Vanderbilt clinical cohort:49 controls and24 reportedT2D donors. HbA1c ranges4.5-10.8%, with14 donors at or above6.5%. All73 source workbooks were checked in preflight. The related external HIPP cohort contains{int(external.n)} adults from the published299-donor raw-curve workbook after excluding4 minors. Its HbA1c range is4.0-6.4%, with76 donors at or above5.7% and none at or above6.5%. This raw-curve adult cohort differs from the earlier295-record PanKbase clinical/trait join, despite the coincident count. HIPP cannot independently validate a descending relationship in high-HbA1c diabetes. No exact RRID overlap was found; this does not rule out undisclosed tissue reuse.

Both sources use glucagon rates in pg/100IEQ/min. The abbreviated HIPP workbook header does not warrant another100-fold conversion: raw basal means reconcile with the published numerical trait. HIPP percent-content rates are calculated as the per100IEQ rate divided by content in pg/IEQ, yielding percent per minute numerically; HPAP supplied fractional-rate values are retained. Neither preparation size nor hormone content is inferred from cohort means.

The primary outcome is the mean of asinh(rate/2) in the IBMX analytical window69-90min minus its mean in the KCl window120-144min. The fixed2pg/100IEQ/min scale was chosen before fitting. These are analytical response windows, not drug-administration windows. They contain effluent/wash dynamics and different glucose contexts; their comparison cannot establish a causal IBMX effect, therapeutic rescue, or maximal secretory capacity. Means rather than unequal-duration AUCs are used. All finite zeros are retained; no clipping, imputation or peak selection is introduced.

The primary donor-level model adjusts for age, sex category and BMI and uses OLS HC3 covariance with Student-t reference. The HbA1c coefficient is per10mmol/mol, corresponding to10/10.929 percentage points. HPAP: {model_string(a1,'transformed-difference units per10mmol/mol')}. The two-primary Holm-adjusted p is{number(a1.p_Holm_two_primaries)}. This does not support the proposed differential-severity relationship; it is not proof of exact equality between stimuli.

HIPP was modeled separately using the same definition: {model_string(external,'transformed-difference units per10mmol/mol')}. This lower-range, related physiological test also remains uncertain. Raw outcomes were not pooled across cohorts, and the HIPP endpoint is not an AA challenge.

The secondary nonlinear HPAP KCl-reserve test uses fixed restricted-cubic HbA1c knots5.0,5.5 and7.86%. Its nonlinear coefficient p is{number(nonlinear.p)}, with two-secondary BH q={number(nonlinear.q_BH_two_secondaries)}. Only8 donors lie above the upper knot. The curve does not establish a compensation-to-failure transition, disease progression or a clinical threshold. The descriptive HIPP lower-range linear KCl-reserve result has p={number(external_kcl.p)}. Figures display adjusted curves only within their observed support, with donor density.

All fixed native-scale, percent-content, asinh-scale1/5, baseline-reference, shifted-window, common-Hb-range and HPAP isolation-year sensitivities are retained in the complete23-model Analysis1 table. No favorable scale or window replaces the primary result. For its primary model, all{d1['bootstrap_valid']} of{d1['bootstrap_requested']} whole-donor bootstrap draws were valid; the percentile95% interval was[{number(d1['bootstrap_percentile_95ci'][0])}, {number(d1['bootstrap_percentile_95ci'][1])}]. Leave-one-donor-out estimates ranged[{number(d1['loo_beta_min'])}, {number(d1['loo_beta_max'])}], spanning zero. Maximum leverage was{number(d1['max_leverage'])}.

Analysis2: calcium-conditioned alpha-cell exocytosis

The fixed5mmol/l glucose cohort comprises{int(a2.n)} clinically complete adults:57 reported without diabetes and8 reportedType2, with HbA1c3.5-7.6%. Reported diagnosis is preserved; it is not reassigned from HbA1c. The archived HumanIslets production donor means reconcile exactly with{counts['complete_paired_cells']} jointly complete alpha-cell records in the corresponding public visualization table. This verifies endpoint pairing. The inferential unit remains65 donors, with one equal-weight row per donor, not519 independent observations.

There are{counts['single_cell_donors']} donors represented by one cell,{counts['two_cell_donors']} by two cells, and{counts['at_least_three_cell_donors']} by at least three paired cells. The public production display contains{counts['primary_cell_exocytosis_exact_zeros']} exact zero exocytosis estimates among the519 cells; no negative exocytosis estimates occur in this release. Calcium entries are already positive magnitudes. The raw RNA-linked version has different coverage and zero/negative entries, and it is not pooled with the production table. The exact author-curation reason for all version differences is not fully documented; no new cutoffs or sign changes were invented.

The primary native-unit model is total exocytosis(fF/pF) ~ HbA1c + calcium entry(pC/pF) + cell size(pF) + age + sex + BMI. OLS HC3 Student-t inference uses58 residual degrees of freedom. The result is{model_string(a2,'fF/pF per10mmol/mol')}; two-primary Holm p={number(a2.p_Holm_two_primaries)}. The result is a conditional between-donor association, not causal mediation, measured fusion efficiency, or localization to a post-calcium molecular defect.

The prespecified same65-donor comparison without calcium gives{model_string(no_ca,'fF/pF per10mmol/mol')}. Therefore the negative association is not created or uniquely uncovered by conditioning on calcium. The direct HbA1c-by-calcium interaction is uncertain: p={number(interaction.p)}, BH q={number(interaction.q_BH_two_secondaries)}. It does not demonstrate altered calcium-to-release coupling.

Several fixed checks support the native-scale direction, but do not resolve all uncertainty. Absolute units were reconstructed by multiplying each cell's normalized endpoint by that same cell's capacitance BEFORE averaging; products of donor means were not used. That sensitivity gives{model_string(absolute,'fF per10mmol/mol')}. Nonlinear calcium adjustment gives p={number(curved_ca.p)}. HuberT regression gives beta={number(robust.beta)}, p={number(robust.p)}, with H1 covariance and normal-reference intervals; these differ from the primary HC3-t method and are not substitute primary inference.

Important sensitivities remain inconclusive. The fixed asinh-transformed exocytosis/calcium model gives{model_string(transformed,'transformed-outcome units per10mmol/mol')}. Requiring at least three paired cells leaves{int(three.n)} donors, including5 reportedT2D, and gives{model_string(three,'fF/pF per10mmol/mol')}. These limitations prevent calling the association scale- or coverage-robust merely because several native-scale models retain negative coefficients.

All{d2['bootstrap_valid']} of{d2['bootstrap_requested']} primary donor-bootstrap draws were valid. The percentile95% interval was[{number(d2['bootstrap_percentile_95ci'][0])}, {number(d2['bootstrap_percentile_95ci'][1])}]. All65 leave-one-donor-out point estimates were negative, ranging[{number(d2['loo_beta_min'])}, {number(d2['loo_beta_max'])}]. Maximum leverage was{number(d2['max_leverage'])}. Stable omission signs and a negative bootstrap interval do not remove the prespecified scale and cell-coverage limitations.

Why this differs from the earlier r4 exocytosis result

The earlier r4 primary exocytosis analysis had77 adults(65 controls,12 reportedT2D), age/sex/BMI adjustment and HC3 normal-reference inference; its estimate was approximately-4.55fF/pF per10mmol/mol,95% CI[-10.36,1.26],p=0.1252. The current primary analysis requires calcium and cell-size availability, includes cell-size adjustment, adds calcium, and uses HC3 Student-t inference with58 residual degrees of freedom. These are different cohorts, covariate models and uncertainty conventions. Comparing their p-values cannot isolate a calcium effect or turn the new subset into independent confirmation.

The descriptive coverage audit identifies12 excluded donors with missing archived calcium:8 controls and4 reportedT2D. All12 have cell-size data. Only{excluded['female_donors']} of12 excluded donors is female, compared with{current['female_donors']} of65 retained donors; the previous77-donor cohort included{old['female_donors']} females. The retained and excluded HbA1c means are approximately{number(current['HbA1c_mean_percent'],4)}% and{number(excluded['HbA1c_mean_percent'],4)}%, respectively, but similar means do not establish missing-at-random selection. Six of65 retained donors and one excluded donor have HbA1c at least6.5%. Some excluded donors have complete cells in a separately retrieved display table; they were not added after results because the archived donor-level eligibility and frozen65-cohort remain authoritative. No missingness weighting, new association or outcome-driven cohort revision was fitted in this audit.

Evidence, reproducibility and submission decision

Independent reconstruction passed{len(qa['checks'])} checks across all{qa['models_independently_reconstructed']} saved models. It rebuilt clinical joins, exact raw windows, transformations, full time curves, all65 paired-cell donor means, absolute-cell products, OLS HC3-t sandwich calculations, Huber IRLS/H1 inference, both5000-draw bootstrap arrays, all omissions and the two declared multiplicity families without importing the root analysis modules. At independent checking, all132 protected ready-folder/root r4 files matched their baseline hashes. Final default verification also checks those files when the surrounding project is available.

The pipeline operates from ten frozen processed public-source caches. It reconstructs the specified features and physiological models; it is not raw-sequencing reproduction or a live data-acquisition workflow. The source manifests, exact package environment, fixed plan, source/feature/code locks and numerical review records are retained. Default run_pipeline.py is read-only verification. Explicit --recompute replays the six fixed stages and can rewrite derived outputs/timestamps; the README explains review and manifest refresh. No journal submission, GitHub upload, author contact or manuscript edit is performed.

The new findings can be retained as a transparent exploratory extension. Analysis2 may provide qualified supporting physiological evidence, but it does not establish a new calcium-specific mechanism or independently validate AA responsiveness. Analysis1 does not support the proposed relative reserve/nonlinear narrative. Existing studies already investigated alpha-cell exocytosis, calcium and maturation in diabetes; a first-discovery claim would be unwarranted. Neither analysis currently justifies replacing r4 with a mechanistically stronger r5. The original r4 AA result and its stated evidence boundaries remain unchanged.

Review files

README.txt and Analysis_status.json: entry point and final review state.
plans/Analysis_plan.txt and Analysis_plan_lock.json: fixed exploratory specification.
data/source_manifest.json: frozen input hashes and original locations.
results/all_models_with_multiplicity.tsv: all31 model rows, units, formulas and declared adjustments.
results/analysis1/: raw time curves, donor features,23 models, curve support, bootstrap, influence and omissions.
results/analysis2/: paired cell/donor features,8 models, bootstrap, influence, omissions and coverage audit.
independent_review/Independent_numerical_verification.json: independent359-check numerical verification and verified-file hashes.
qa/protected_r4_baseline.json:132 protected r4 file hashes.
figures/Figure_public_physiology_A_H.svg and .png: eight-panel exploratory figure.
figures/Figure_public_physiology_A_H_caption.txt: full figure caption and limitations.
OUTPUT_MANIFEST.json: final settled artifact hashes, written after independent output review.

Primary sources and prior mechanistic context

Evans-Molina etal. Heterogeneous endocrine cell composition defines human islet functional phenotypes. Nature Communications2026. https://doi.org/10.1038/s41467-026-70689-5 . Published299-donor HIPP source workbook and related physiological reference.
Ewald etal. HumanIslets.com: Improving accessibility, integration, and usability of human research islet data. Cell Metabolism2025;37:7-11. https://doi.org/10.1016/j.cmet.2024.09.001 . HumanIslets resource; final publication2025, first online2024.
Omar-Hmeadi etal. Paracrine control of alpha-cell glucagon exocytosis is compromised in human type-2 diabetes. Nature Communications2020. https://doi.org/10.1038/s41467-020-15717-8 . Prior human exocytosis/paracrine evidence, not a new result of this analysis.
Dai etal. Heterogenous impairment of alpha cell function in type2 diabetes is linked to cell maturation state. Cell Metabolism2022;34:256-268.e5. https://doi.org/10.1016/j.cmet.2021.12.021 . Prior calcium/glucose/maturation evidence.
PanKbase dynamic-perifusion standard: https://data.pankbase.org/standards/islet-dynamic-perifusion/ . Analytical and administration windows differ by design.

{full_model_table(models)}
'''
    REPORT.write_text(report,encoding='utf-8')
    status = read_json(STATUS) if STATUS.exists() else {}

    status.setdefault('completion_status','analyses_complete_pending_final_review')
    status.setdefault('final_review_passed',False)
    status.update({
        'date':'2026-12-15', 'timezone':'Asia/Shanghai',
        'scope':'Public-data physiological analyses1and2; original r4 unchanged.',
        'report':{'path':REPORT.name,'sha256':sha(REPORT)},
        'plan':{'path':'plans/Analysis_plan.txt','sha256':summary1['plan_sha256'],
                'local_exploratory_not_public_preregistration':True,'prior_results_known':True},
        'analysis1':{'primary':model_dict(a1),'external_lower_range':model_dict(external),
                     'secondary_nonlinear':model_dict(nonlinear),
                     'interpretation':'No supported differential IBMX/KCl severity association or nonlinear KCl narrative; not proof of exact equality.',
                     'primary_diagnostics':d1},
        'analysis2':{'primary':model_dict(a2),'same65_without_calcium':model_dict(no_ca),
                     'secondary_interaction':model_dict(interaction),'asinh_sensitivity':model_dict(transformed),
                     'at_least_three_cells':model_dict(three),'absolute_units':model_dict(absolute),
                     'source_counts':counts,'primary_diagnostics':d2,
                     'interpretation':'Native-scale subset association with uncertain scale/cell-coverage checks; no calcium-specific localization or independent AA validation.'},
        'coverage_audit':{'path':'results/analysis2/coverage_audit.json','excluded_donors':12,
                          'excluded_reported_Type2':4,'missing_archived_calcium':12,
                          'association_fit_performed':False},
        'numerical_review':{'passed':True,'checks':len(qa['checks']),
                            'models':qa['models_independently_reconstructed'],
                            'path':str(qa_path.relative_to(BASE)),'sha256':sha(qa_path)},
        'r4_protection':{'protected_files':132,'independent_integrity_check_passed':True,
                         'baseline':'qa/protected_r4_baseline.json','manuscript_or_reference_edits':False},
        'reproducibility':{'entry_point':'run_pipeline.py','scope':'Frozen processed public-source caches; no live downloads or raw-sequencing workflow.',
                            'default_read_only':True,'explicit_recompute':'--recompute'},
        'figure':{'svg':'figures/Figure_public_physiology_A_H.svg',
                   'png':'figures/Figure_public_physiology_A_H.png',
                   'caption':'figures/Figure_public_physiology_A_H_caption.txt'},
        'manuscript_or_r5_created':False,'new_independent_AA_validation':False,
        'submission_recommendation':'Retain r4 unchanged; this extension does not establish a new mechanism.'})
    STATUS.write_text(json.dumps(status,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(json.dumps({'report':str(REPORT),'report_sha256':sha(REPORT),'status':str(STATUS),
                      'models_reported':len(models),'new_models_fitted':0},indent=2))


if __name__=='__main__':
    build()
