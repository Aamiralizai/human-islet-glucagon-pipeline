# T2D glucagon integrative analysis pipeline

Analysis code accompanying **“Higher HbA1c is associated with reduced amino acid evoked glucagon responsiveness in human islets.”**

The pipeline reconstructs the retained scientific analyses and figures from explicitly declared source and processed inputs. It covers observed human-islet glucagon responses, clinical and molecular associations, construction-null simulations, controlled estimator benchmarks, censoring and prediction sensitivities, source audits, and a related external HumanIslets analysis.

The primary cohort contains 112 donors, including 43 with type 2 diabetes. The external analysis concerns depolarization-evoked alpha-cell exocytosis; it is an inconclusive related-endpoint comparison, not an independent replication of amino acid stimulated intact-islet secretion. Nutrient specificity and causality are not established by this study.

## What is included

- Portable Python analysis and figure-generation code, including its local modules.
- Locked scientific package versions and analysis plans.
- Checksums for 198 declared source files and 45 processed evidence inputs.
- Schemas and reference hashes for 72 analytical output tables.
- A reviewed subset of 34 aggregate reference tables, without donor/run/cell rows.
- Input checks, numerical verification, and optional comparison with a local reference run.

Source research data, donor/cell records, source spreadsheets, manuscript files, reference-manager libraries, author contact details, and private reproduction outputs are excluded. Obtain data under each originating resource's terms; see [Data access](DATA_ACCESS.md).

## Setup

The recorded scientific environment used Python 3.13.11 on Windows. The code does not require Microsoft Word or the document-building environment. Use a separate Python environment and install the recorded scientific dependencies:

```text
python -m pip install -r requirements.txt
python run_pipeline.py --list-stages
python -m unittest discover -s tests -v
```

The package versions are a record of the tested environment, not a claim that every operating system or Python version has been validated.

## Prepare local inputs

Keep the source data, evidence inputs, and results **outside this repository**. The input manifests preserve relative paths and SHA-256 hashes; filenames alone do not establish that inputs match.

For a person with authorized access to the original project snapshot, the local preparation helper copies only the declared scientific inputs into a separate private directory:

```text
python scripts/prepare_local_inputs.py --project-root "<original-project-folder>" --destination "../glucagon_private_data"
```

This creates `source/` and `evidence/` below the destination. It does not make those data suitable for public redistribution. Other users must obtain the source data directly and assemble the declared paths and processed dependencies described in [Data access](DATA_ACCESS.md). Some historical processed inputs cannot currently be regenerated from a complete recovered upstream workflow.

Check the complete input set before starting the analyses:

```text
python run_pipeline.py --source-root "../glucagon_private_data/source" --evidence-root "../glucagon_private_data/evidence" --output-dir "../glucagon_results" --check-inputs
```

## Run the analyses

Choose a fresh results directory outside the repository and outside both input directories:

```text
python run_pipeline.py --source-root "../glucagon_private_data/source" --evidence-root "../glucagon_private_data/evidence" --output-dir "../glucagon_results"
```

Use `--resume` to reuse compatible completed stages after an interrupted run. For comparison against an available private reference release, add `--reference-results "<reference-results-folder>"`. The runner checks the declared inputs, records execution, regenerates scientific outputs, and performs numerical verification. Inspect `verification_results.json` and the stage logs before interpreting a run as successful. Input-only checks create `inputs_verified.json`; the same output directory may then be used for the full run.

The full workflow includes simulation, resampling, and imputation analyses; a code-only check does not execute the complete research pipeline. See [Reproducibility](REPRODUCIBILITY.md) for the boundaries of the claim and the output-table comparison.

The redesigned publication figures are generated automatically in
`<output-dir>/publication_figures/`: five main multipanel figures, five
supplementary figures and the graphical abstract, each as SVG, vector PDF and
300 dpi PNG. Their source and rendering manifest is checked before the run
passes. See [Figure reproduction](FIGURES.md) for the panel map and a
figure-only command using an existing verified analysis run.

## Repository layout

| Path | Purpose |
| --- | --- |
| `run_pipeline.py` | Scientific workflow entry point |
| `code/retained/` | Retained analysis stages and their local modules |
| `code/analyse_humanislets.py` | External related-endpoint analysis |
| `code/reconcile_audits.py` | Source and sensitivity audits |
| `code/build_publication_figures.py`, `code/publication_figures/` | Redesigned publication figures and their shared plotting code |
| `plans/` | Frozen external-analysis plan and lock |
| `manifests/` | Input declarations and expected output schemas/hashes |
| `scripts/` | Local input preparation and verification helpers |
| `reference_results/` | 34 reviewed aggregate reference tables and their manifest |
| `tests/` | Boundary checks and explicitly synthetic numerical smoke tests |
| `docs/` | Data-access, reproducibility, and validation notes |

The local full-run validation is recorded in [Validation](VALIDATION.md). The GitHub workflow is configured for code and synthetic numerical checks; no hosted GitHub run is implied by local preparation.

## Citation and release metadata

See [Citation information](../CITATION.md). Approved software authors and a permanent repository identifier have not been invented; `CITATION.cff.example` is a template for the authors to finalize. See [Licensing](../LICENSING.md) for the current code and third-party data status, and the [Upload checklist](../UPLOAD_CHECKLIST.md) before public release.

This folder is an upload candidate. Preparing it does not publish a repository or deposit any data.

