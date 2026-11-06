# BASS

| | |
|---|---|
| Paper | Li, Z., Zhou, X. *BASS: multi-scale and multi-sample analysis enables accurate cell type clustering and spatial domain detection in spatial transcriptomic studies.* Genome Biol 23, 168 (2022). https://doi.org/10.1186/s13059-022-02734-7 |
| Official code | https://github.com/zhengli09/BASS |
| Vendored copy | `vendor/BASS` (submodule, commit `5c2690f`, 2025-05-04, v1.1.0.017) |
| Language | R (Rcpp / RcppArmadillo); deps GIGrvg, harmony, label.switching, mclust, SPARK (GitHub) |
| Workflow followed | authors' vignettes https://zhengli09.github.io/BASS-Analysis/ (STARmap / DLPFC) |
| License | GPL-3 (`vendor/BASS/LICENSE.md`) |

BASS is a Bayesian hierarchical model that infers **cell types and spatial domains jointly**, across one or more
samples. Both `C` (cell types) and `R` (domains) are fixed in advance, which fits the benchmark's equal-resolution rule.

## Run

```powershell
& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" bass\run_bass.R --config config\bass_xenium_mouse_brain.yaml
```

Install (needs Rtools / a C++ toolchain): `remotes::install_github("xzhoulab/SPARK")` then
`remotes::install_local("vendor/BASS")` (or `remotes::install_github("zhengli09/BASS")`); see `scripts/setup_r.R`.

## Inputs / parameters

`input.type: prepared` only (one folder or a list for multi-sample). Raw counts; `BASS.preprocess` does
log-normalisation, gene selection (`hvgs` or `sparkx`), PCA and harmony batch correction (multi-sample). Counts are
densified (genes x cells) as the package requires. MCMC length: `burnin` / `nsample` (vignette 2000 / 5000).

## Outputs (`outputs/bass/<run_id>/`)

`labels.csv` (domains), `coordinates.csv`, `run_metadata.json` (no embedding: BASS outputs labels only),
`native_results/{bass_labels.csv (cell type + domain per cell), celltype_by_domain_counts.csv,
domain_celltype_composition_pi.csv (estimated composition of each domain)}`.

## Test status

See the README test report.
