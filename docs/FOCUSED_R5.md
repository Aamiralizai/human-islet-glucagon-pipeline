# Focused r5 reproduction

The core workflow regenerates the primary secretion results and the original numbered figures from the 198 declared source inputs and 45 frozen processed evidence fixtures. Its expected outputs include the historical gene-panel calculation. The focused r5 supplement uses a corrected T07 table for the SSTR3 input defect. The correction changed three fitted SSTR3 rows and their matched sample size while preserving the model definitions and primary clinical results.

## Experimental extensions

Source files for the analyses are under the original phase names in ../extensions/ (relative to this file). These code snapshots depend on the phase-local plans, caches, manifests and source objects in the authorised scientific workspace. Scientific evidence provenance and substage entry points are pinned in ../manifests/r5_source_map.json. Six aggregate model tables and aggregate splice accounting are in ../reference_results/r5/. The source files and aggregates carry their original estimates and decision rules.

Run the historical commands in an isolated copy of the authorised project tree. Start each working run from the settled source manifests. The programme and physiology replay commands may overwrite derived files in that working copy. Some stage manifests include session metadata, so the numerical and byte-level checks have different scopes.

| Analysis | Run from the isolated project root | Checks and input boundaries |
| --- | --- | --- |
| Perturbation-derived RNA programme | python Public_data_extension_2026-12-15/run_extension.py --recompute-statistics | Replays fixed statistics using the frozen signature, compact donor RNA and clinical caches. Upstream R derivation and extraction have their own recorded inputs. The orthogonal Patch-seq test stopped at its coverage gate. |
| Related public physiology | python Public_physiology_analyses_2026-12-15/run_pipeline.py --recompute | Uses hash-checked processed HPAP/HIPP and HumanIslets files, frozen model terms, fixed sensitivity families and independently reviewed numerical values. |
| SSTR3 legacy-input correction | python SLC7A2_calibration_2026-12-16/code/run_pipeline.py --mode legacy-replay | Requires the verified complete publisher expression tables and original matched inputs. The isolated replay compares the 108 legacy definitions before substituting the corrected input. |
| SLC7A2 feasibility | python SLC7A2_calibration_2026-12-16/code/run_pipeline.py --mode replay | Recounts retained regional evidence and checks the futility bound. The planned biological association was stopped. |
| Initial methylation coverage | python Methylation_purity_coverage_pilot_2026-12-16/code/run_pilot.py replay | Replays from retained indexed byte-range and parser caches, preserving the original technical scope. |
| Mixture-aware DNA and AA associations | python Methylation_purity_resolution_AA_2026-12-16/code/run_pipeline.py replay-analysis | Uses fixed paired preparations, model gates and finite resample accounting. The optional replay-all mode additionally requires the retained measurement cache. |
| Cysteine data-access audit | python Cysteine_public_data_audit_2026-12-16/code/run_audit.py --verify | Checks the frozen retrieval review. The access question remained unresolved and a biological model was never fitted. |

Recompute commands require the phase environments recorded in the private project and the included requirements files. The packaged calibration scripts read the frozen library order from the private `donor_roles.json` path set in `GLUCAGON_PRIVATE_ROLES`. When running packaged extension scripts from a copy in the private project, add the code checkout to `PYTHONPATH`. Their reported dependencies can include R or platform-specific parsing tools. These results are evidence from the original public datasets and documented measurements. GitHub checks test packaged code and aggregate integrity.

## Assemble the numbered SVGs

Generate the archived core figures with run_pipeline.py. Use the reviewed r5 assets for S4 and S6–S10, including the corrected S4 gene panel and portrait S8/S9. Their exact copies are the files matching those numbers in the submission folder. The stage source supplies the plotting logic and inputs for each extended result. The focused reflow and labelling provenance is recorded in the original r5 revision folder. The command below accepts figures rendered into a distinct external directory or the frozen reviewed assets.

    python run_pipeline.py assemble-figures --core-figures "<core-results>/publication_figures" --extension-figures "<r5-rendered-assets>" --output-dir "<new-focused-svg-folder>"

The assembly renders Figure 1, the study workflow, from the verified cohort summaries in the repository. The archived Figures 2–4 become final Figures 2–4. Archived Figures 1 and 5 become S11 and S12. Supplementary Figures S1–S10 retain their numbers. The assembly command validates the SVGs and applies anonymized donor labels to S8 and S10. The six-panel workflow is generated by scripts/build_workflow_figure.py in SVG and PDF formats. Figures may plot donor-level values, so the generated SVG directory belongs outside the public code checkout.


## Local check for this package

The packaged core runner completed 15 stages and passed all 22 checks against the archived baseline. All 72 compared tables agreed. The focused submission and numerical archive also passed their integrity checks. See [the local verification summary](focused_validation_summary.json).
