# Publication figure reproduction

The scientific runner generates the revised multipanel publication figures after
the retained analyses, HumanIslets analysis and source audit. Generated figures
belong outside the public repository because several contain donor observations.

## Final Figure 1

Run `python scripts/build_workflow_figure.py ../figures/Figure1.svg --png` to render the study workflow in six colours. The assembly command in the README creates the full submission set. It moves the core simulation figures to S11 and S12, keeping the workflow as Figure 1.

## Intermediate figures before submission numbering

Run the documented `run_pipeline.py` command with authorized input directories.
The stage `build_publication_figures.py` writes to
`<output-dir>/publication_figures/`. It produces five main figures, five
supplementary figures and the graphical abstract, each as an editable SVG,
vector PDF and 300 dpi PNG. Earlier diagnostic figures remain under
`retained_analyses/figures/`; the publication set has the canonical Figure1-5 and
SupplementFigure1-5 filenames.

| Figure | Panel labels | Focus |
| --- | --- | --- |
| Figure 1 | a-h | Construction null, reference loadings and model recovery |
| Figure 2 | a-i | Observed amino acid response and HbA1c |
| Figure 3 | a-i | Matched alternative explanations and AA-KCl specificity |
| Figure 4 | a-i | Timing contrasts and measurement assumptions |
| Figure 5 | a-i | Observation-mechanism-dependent measurement benchmark |
| Supplementary Figure 1 | a-f | Retained protocol and observed donor profiles |
| Supplementary Figure 2 | a-h | Matched insulin-glucagon analyses |
| Supplementary Figure 3 | a-f | Inferred flags and fixed transformation sensitivities |
| Supplementary Figure 4 | a-i | Molecular programme and whole-islet modality integration |
| Supplementary Figure 5 | a-i | Related external exocytosis endpoint and uncertainty |
| Graphical abstract | a-c | Primary response and distinct external endpoint |

## Regenerate figures from an existing verified run

```text
python code/build_publication_figures.py --source-root "../glucagon_private_data/source" --results-dir "../glucagon_results" --output-dir "../glucagon_results/publication_figures"
```

Use `--group main` or `--group supplementary` for a partial inspection render;
the integrated pipeline always generates the complete collection. Rendering
does not refit the primary clinical or external inferential models. The modules
read verified coefficients and intervals, and construct descriptive plots from
the declared inputs. Original source inputs are not modified.

`figure_manifest.json` records each panel's source information, actual panel
labels and file checksums. The final verifier checks all 11 figure identities,
all three formats, 300 dpi PNG metadata, SVG vector content without embedded
raster images, and panel letters in both the manifest and SVG. These automated
checks supplement visual inspection; they do not certify journal layout or
scientific interpretation on their own.

```text
python scripts/verify_results.py --source-root "../glucagon_private_data/source" --output-dir "../glucagon_results" --require-publication-figures
```

Original data-access conditions continue to apply. Publish the code and reviewed
aggregate reference outputs; keep generated donor-point figures and full local
results out of the public code folder. The primary external endpoint remains
inconclusive and differs from intact-islet AA-stimulated secretion. See
[data access](DATA_ACCESS.md) and [reproducibility](REPRODUCIBILITY.md).
