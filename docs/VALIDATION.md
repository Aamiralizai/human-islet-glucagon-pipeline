# Local validation of the publication-figure pipeline

Validated on **24 November 2026**, using Python 3.13.11 on Windows. The final
portable runner completed all **15 stages from a fresh results directory**,
including the redesigned publication figures, using authorized inputs held
outside the public repository.

| Check | Result |
| --- | --- |
| Declared scientific source inputs | 198/198 hashes verified before and after the run |
| Frozen processed evidence fixtures | 45/45 hashes verified before and after the run |
| Scientific and rendering verification | 22/22 checks passed |
| Full analytical baseline | 72/72 tables matched; zero differences |
| Public aggregate references | 34/34 tables matched; zero differences |
| Publication figure collection | Five main figures, five supplementary figures and graphical abstract |
| Figure formats | 11 SVGs, 11 PDFs and 11 PNGs at 300 dpi |
| Vector/panel integrity | SVGs have vector paths, no embedded raster images, and the declared panel labels |
| Data-free safety and synthetic numerical/integrity tests | 11/11 passed |
| Python syntax | All scientific, figure, helper and test files parsed successfully |

Table comparisons use `rtol=1e-10` and `atol=1e-12`; the declared source-file
path column in the censoring audit is normalized before comparison. This is a
numerical comparison, not a claim that every generated file has identical bytes
across runs or computers.

The scientific checks independently reconstruct the AA phenotype and OLS/HC3
estimates, verify raw-to-processed Penn observations, benchmark summaries and
imputation pooling, and check the external related-endpoint estimates. Figure
verification checks the complete rendering manifest, all file hashes/sizes,
actual SVG panel letters, vector content and PNG resolution. It supplements
visual inspection and does not certify every aspect of layout or interpretation.

The synthetic suite checks robust regression, analytic likelihood gradients,
the full HumanIslets software workflow on fabricated inputs and detection of
altered, rasterized or mislabeled figure artifacts. Synthetic results provide
no biological evidence.

GitHub Actions is configured for Windows and Linux, but **hosted CI has not yet
been executed**. Hosted checks use synthetic data and do not reproduce the
restricted-data research pipeline. Generated research figures and full donor
outputs remain outside the public code folder.

The public [validation summary](validation_summary.json) contains aggregate
counts, comparison results and code hashes without donor records. See
[figure reproduction](FIGURES.md), [reproducibility](REPRODUCIBILITY.md) and the
[public file manifest](../PUBLIC_FILE_MANIFEST.json).

This establishes reproduction from declared raw and frozen processed inputs.
It does not recover unavailable upstream workflows, establish independent
biological replication, or turn the inconclusive external endpoint into a
successful replication.
