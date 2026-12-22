# Data access and input preparation

Prepared 24 November 2026. This repository distributes analysis code and input declarations; it does not redistribute source or donor-level research data.

## Originating resources

| Resource | Access route | Relevant conditions |
| --- | --- | --- |
| Human Pancreas Analysis Program (HPAP) / associated human-islet source data | Obtain applicable datasets directly through the [HPAP portal](https://hpap.pmacs.upenn.edu/) and any originating resource specified by the input provenance. | The [HPAP user agreement](https://hpap.pmacs.upenn.edu/user-agreement) prohibits redistribution and directs users to obtain data through the resource. Follow its registration/access process and [citation instructions](https://hpap.pmacs.upenn.edu/citation). |
| HumanIslets | Obtain the applicable production export directly from [HumanIslets](https://www.humanislets.com/). | Read the [terms of service](https://www.humanislets.com/tos) and preserve the required resource, funding, donor/organ-organization, ethics, underlying-data, and access-date acknowledgements. A blanket data redistribution licence was not identified during release preparation, so source exports are not bundled. |
| Historical processed molecular, imaging, and estimator inputs | Consult the manifest provenance and obtain the retained processed files from an authorized holder or reconstruct them from the originating resource where a complete upstream workflow exists. | This repository does not replace the originating data terms. Some original upstream workflows or matrices were unavailable; see [Reproducibility](REPRODUCIBILITY.md). |

Use the current resource access workflow. Do not rely on a committed guest-session link, temporary workspace URL, or an old portal banner count as a versioned data specification.

The frozen HumanIslets production export used for this analysis was downloaded on 23 November 2026. Its ZIP SHA-256 was `cbf3ce5a4367e1aec77540df608e0135d9c4d5acc7e55c84fff749a4e1261df0`. That export returned 547 donor records before analysis selection. The primary adult related-endpoint analysis contains 77 donors. A fresh export may differ; the manifests identify the actual retained input files.

## Where inputs belong

The public input manifest is `manifests/scientific_inputs.json`:

- `source`: 198 scientific files with byte counts and SHA-256 hashes. Donor-specific entries use placeholder paths.
- `evidence`: 45 named processed dependencies, also with byte counts and SHA-256 hashes.

Use the authorized private inventory to preserve the original relative tree below a private source root. Keep evidence filenames below a separate private evidence root. Both roots must be outside the repository. Keeping these folders outside the checkout reduces the chance that a data file is accidentally included in a public commit.

For an existing authorized project snapshot:

```text
python scripts/prepare_local_inputs.py --project-root "<original-project-folder>" --destination "../glucagon_private_data" --input-manifest "<private-config-folder>/scientific_inputs_private.json"
```

The helper prepares `source/` and `evidence/` under the private destination, alongside `scientific_inputs_private.json` and `donor_roles.json`. The two JSON files record the authorized paths and cohort selectors. The local project keeps them under `R5_revision_2026-12-16/private_reproduction/`. It does not download restricted resources, bypass access controls, recover missing historical upstream inputs, or authorize redistribution. Use its report to resolve missing files or checksum mismatches before running the analyses.

For a new user without that snapshot, acquire the source data directly under the relevant terms, then obtain the authorized private inventory and match the source paths and hashes. The present code release alone cannot supply the missing processed dependencies or guarantee that a current portal export is identical to the historical input version. Contact the study authors through their approved public contact route for availability of processed dependencies; no unapproved personal contact details are included here.

Check the assembled inputs:

```text
python run_pipeline.py --source-root "../glucagon_private_data/source" --evidence-root "../glucagon_private_data/evidence" --output-dir "../glucagon_results" --check-inputs
```

## Public and private outputs

Donor/run/cell rows, metadata exports, source workbooks, compact donor molecular matrices, serialized objects, private logs containing source paths, and full local reproduction archives stay outside the repository. A processed table can remain subject to its originating data conditions.

The included `reference_results/` folder contains only 34 reviewed aggregate reference tables, with no donor-ID columns, donor/run/cell records, or absolute local paths. Its manifest identifies each table and its review scope. This aggregate subset does not provide the underlying data or replace resource access.

Reviewed aggregate coefficients, uncertainty intervals, diagnostic summaries, and nonidentifying figures may be considered separately for a release after confirming resource terms and the study's approved sharing scope. The input manifests and code do not themselves grant permission to publish any source or derived dataset.

Public availability of a source is distinct from an institutional ethics determination for secondary analysis. This repository does not assert that a formal exemption or other determination has been obtained.
