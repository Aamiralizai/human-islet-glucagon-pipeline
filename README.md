# Human islet glucagon analysis

This pipeline accompanies **Higher HbA1c is associated with reduced amino acid evoked glucagon responsiveness in human islets**. It includes the 112-donor primary analysis, exploratory public-data analyses, reviewed aggregate results and the figure assembly command.

## Install and verify

Use Python 3.13 and the dependencies in `requirements.txt`.

    python -m pip install -r requirements.txt
    python scripts/check_upload.py
    python run_pipeline.py verify
    python -m unittest discover -s tests -v

Repository checks verify source and aggregate file integrity. The test suite uses synthetic data. To check the local submission package and the scientific source files, run:

    python run_pipeline.py verify --submission-dir "<submission-folder>" --project-root "<original-project-folder>"

Manuscript checks compare Word package contents with the release snapshot, excluding the self-referential commit hash in the code link and its display text.

## Reproduce the primary results

Obtain the authorized source inputs, processed dependencies and private configuration described in [Data access](docs/DATA_ACCESS.md). Keep their storage outside the repository.

    python scripts/prepare_local_inputs.py --project-root "<original-project-folder>" --destination "<private-input-folder>" --input-manifest "<private-config-folder>/scientific_inputs_private.json"
    python run_pipeline.py reproduce --source-root "<private-input-folder>/source" --evidence-root "<private-input-folder>/evidence" --output-dir "<private-results-folder>"

See [Core workflow](docs/CORE_WORKFLOW.md) for the stages and numerical checks and [Additional analyses](docs/FOCUSED_R5.md) for the exploratory methods and input dependencies.

## Draw Figure 1

    python scripts/build_workflow_figure.py ../figures/Figure1.svg --png

This command produces the coloured study workflow as editable SVG, vector PDF and a PNG for Word. It uses the published cohort counts and analysis windows and runs without individual donor records. The manuscript uses Arial. Other systems use Liberation Sans or DejaVu Sans when Arial is unavailable.

## Assemble the figures

    python run_pipeline.py assemble-figures --core-figures "<private-results-folder>/publication_figures" --extension-figures "<reviewed-extension-assets>" --output-dir "<new-figure-folder>"

Assembly generates Figure 1, applies the final numbering and uses anonymous donor labels in Supplementary Figures S8 and S10. This checkout contains the analysis and figure assembly code. Cite the Git commit used for a run and the originating data resources. See [Licensing](LICENSING.md) and [citation information](CITATION.md).
