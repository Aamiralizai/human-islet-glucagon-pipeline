# Reproducibility scope



This release supports numerical reproduction **from declared source and processed inputs**. It does not claim to reconstruct every historical step from original raw measurements to the manuscript. The input declarations are `manifests/scientific_inputs.json`; the expected analytical tables are declared in `manifests/expected_outputs.json`.

## Recomputed analyses

The scientific runner executes the following groups of analyses without building or editing Word documents:

1. Observed amino acid minus basal glucagon responses, clinical associations, hormone-content comparisons, timing and influence sensitivities, and paired donor bootstraps.
2. Late-output components, matched-hormone associations, corrected clinical/protocol comparisons, and molecular programme associations using declared compact inputs.
3. Construction-null simulations, controlled estimator benchmarks, conditional imputations, positive-concentration sensitivity, and donor-based prediction with training-only preprocessing.
4. Main and supplementary scientific figures.
5. The planned HumanIslets analysis and source/metadata, timing, eligibility, duplicate-trace, and measurement-flag audits.
6. Scientific invariants and comparison with the declared output baseline; an optional local reference folder supports numerical table-by-table comparison.

The external HumanIslets endpoint is depolarization-evoked alpha-cell exocytosis. Its primary model includes 77 adults, including 12 with type 2 diabetes, and gives an inconclusive HbA1c association. It does not reproduce the primary amino acid challenge. Same-program cohort expansion and metadata reconciliation are internal sensitivities, not independent external validation.

## Frozen dependencies and missing upstream steps

| Dependency | What is reproduced | Boundary |
| --- | --- | --- |
| Deposited secretion fractions and retained donor metadata | Observed response construction and retained clinical analyses | The historical `Donor_Summary_216.xlsx` workbook was unavailable. Same-donor metadata cross-checks do not recover its full original assembly. |
| Archived seven-window GLS estimates | Downstream retained calculations conditional on those estimates | The complete historical upstream GLS extraction is not rerun from raw measurements. |
| Sorted-expression matrices and oxygen/calcium features | Downstream molecular/functional associations | Their complete original raw-data extraction and preprocessing chain is not reconstructed here. |
| Compact single-cell donor gene/count and state summaries | Local programme scaling, regression, and retained sensitivities | The large single-cell object is not reloaded; original cell-level extraction is not repeated. |
| Historical reference loadings | Construction-null comparisons conditional on frozen loadings | The original reference donor trait matrix was unavailable. |
| Archived source exports and stored inferred flags | Source reconciliation and explicitly specified parser sensitivities | An inferred floor flag does not authenticate a laboratory lower limit of quantification. Stored flags remain distinguishable from current parser replay. |

The workflow does not rerun retired latent-model, invalid pooling, or historical respiratory-exclusion claims. Availability of code for a downstream analysis does not imply that its missing upstream inputs have been recovered.

## Inputs and preservation

- The public manifests contain relative paths, sizes, and SHA-256 hashes, without bundling the data.
- There are 198 declared scientific source files and 45 declared processed evidence files. A matching file count is insufficient; checksums must match.
- Source and evidence roots must lie outside the repository. The output directory must also lie outside the repository and be disjoint from both input roots.
- Input data are read-only to the workflow. The local preparation helper copies authorized inputs without changing the original project files.
- A new source export may have changed values, coverage, or formatting. Treat that as a new analysis input version; do not silently substitute it for the frozen release.

## The 72-table baseline

The full private baseline comprises 47 retained-analysis tables, 13 HumanIslets tables, and 12 source-audit tables. The original complete runs agreed across these 72 analytical tables. That historical comparison is separate from verification of this portable upload candidate, whose current results are recorded in [Validation](VALIDATION.md).

`manifests/expected_outputs.json` declares table locations, schemas, and provenance hashes. With `--reference-results`, verification also compares a new run with a local reference release using explicit numeric tolerances and normalized source paths. A byte-level difference in an embedded local path is distinguishable from a changed numerical estimate. Read the verifier's comparison results; do not assume that a successfully created file has passed its numerical checks.

`reference_results/` contains a reviewed public subset of 34 aggregate TSV tables. It excludes donor/run/cell rows and preserves the release-relative subdirectories. Its own manifest records the scope, schema, size, and SHA-256 hash of each file. This subset supports aggregate comparison; it is not the full 72-table private baseline and does not supply the input data.

## Commands and interpretation

List the stage plan without research inputs:

```text
python run_pipeline.py --list-stages
```

Check all declared inputs without running scientific stages:

```text
python run_pipeline.py --source-root "../glucagon_private_data/source" --evidence-root "../glucagon_private_data/evidence" --output-dir "../glucagon_results" --check-inputs
```

Run into a fresh results directory, optionally with a local baseline:

```text
python run_pipeline.py --source-root "../glucagon_private_data/source" --evidence-root "../glucagon_private_data/evidence" --output-dir "../glucagon_results" --reference-results "<reference-results-folder>"
```

`--resume` reuses stage completions with matching input/code signatures, and final verification checks their resulting products. It does not verify every cached stage product before deciding to skip that stage. If cached outputs are missing or corrupted, use a fresh results directory to regenerate them. Use a fresh output directory for a release validation after analytical changes.

Run scientific verification again without rerunning the analysis stages:

```text
python scripts/verify_results.py --source-root "../glucagon_private_data/source" --output-dir "../glucagon_results" --reference-results "<reference-results-folder>"
```

The output root records `inputs_verified.json`, `inputs_after_run.json`, `environment.json`, `pipeline_state.json`, `verification_results.json`, and `output_manifest.json`; stage logs are under `logs/`. Scientific tables and figures retain the `retained_analyses/`, `analysis/humanislets/`, and `audit/` subdirectories.

Data-free tests run with `python -m unittest discover -s tests -v`. They check input/output boundaries and use explicitly synthetic inputs for numerical smoke coverage: HC3 calculations against an independent implementation, likelihood gradients against finite differences, capacity cancellation, and an end-to-end synthetic HumanIslets workflow with an independent coefficient/standard-error comparison. Synthetic records are not study donors and are not added to research outputs.

The configured GitHub workflow runs code checks and these synthetic tests on Windows and Ubuntu with Python 3.13. These checks do not establish reproduction of the research results without the declared data. Full validation reports and donor-level outputs belong in the private results directory; only a reviewed aggregate validation summary belongs in the public repository. A configured workflow is distinct from an observed hosted run.

Numerical checks do not certify manuscript wording, reference-manager integrity, ethics determinations, figure layout, authorship, or journal submission readiness. Those are separate review tasks.
