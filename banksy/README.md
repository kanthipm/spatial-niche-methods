# BANKSY

| | |
|---|---|
| Paper | Singhal, V., Chou, N., Lee, J. et al. *BANKSY unifies cell typing and tissue domain segmentation for scalable spatial omics data analysis.* Nat Genet 56, 431–441 (2024). https://doi.org/10.1038/s41588-024-01664-3 |
| Official code | https://github.com/prabhakarlab/Banksy (R, Bioconductor package `Banksy`); Python port: https://github.com/prabhakarlab/Banksy_py |
| Vendored copy | `vendor/Banksy` = `devel` branch, commit `77dcbf4` (2026-09-29), package version 1.9.5 |
| Language | R (>= 4.4). Devel branch has C++ (Rcpp) code, so Windows needs Rtools |
| Docs | https://prabhakarlab.github.io/Banksy (vignettes also in `vendor/Banksy/vignettes/`) |
| License | `vendor/Banksy/LICENSE` |

## What the runner does

`banksy/run_banksy.R` is the package README "Quick start" / vignette workflow driven by a YAML file:

1. Build a `SpatialExperiment` from the input (bundled data, CSV, Matrix Market or an `.rds`).
2. Optional QC on total counts and normalisation to mean library size (`scuttle`), as in the README.
3. `Banksy::runBanksyPCA` (lazy PCA, one or more `lambda` values; `group` = sample column for multi-sample data).
4. Optional `Banksy::runBanksyUMAP`.
5. `Banksy::clusterBanksy` (leiden / louvain / kmeans / mclust), optional `connectClusters`, optional `smoothLabels`.
6. Write CSV outputs + the full `SpatialExperiment` + metadata.

All BANKSY calls are the package's own functions; nothing of the algorithm is re-implemented.

## Run

```powershell
# from the repo root (add R to PATH or use the full path to Rscript.exe)
& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" banksy\run_banksy.R --config config\banksy_example.yaml
& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" banksy\run_banksy.R --config config\banksy_example_csv.yaml   # after scripts/make_example_csv.R
```

`--run_id <name>` overrides the run id from the config.

## Inputs

Set `input.type` in the config:

| type | files | notes |
|---|---|---|
| `builtin_hippocampus` | none | `Banksy::hippocampus`, VeraFISH mouse hippocampus, 129 genes x 10,944 cells (bundled with the package) |
| `builtin_rings` | none | small simulated `SpatialExperiment` bundled with the package |
| `csv` | `expression` (genes x cells, first column gene names, header = cell ids), `coordinates` (id, x, y[, z]), optional `metadata` (id + columns) | see `data/example_csv/` after running `scripts/make_example_csv.R` |
| `mtx` | `expression` (.mtx genes x cells), `features`, `barcodes`, `coordinates`, optional `metadata` | 10x-style triplet |
| `rds` | `path` to a saved `SpatialExperiment` | must already contain `counts` (or the assay named in `assay_name`) and `spatialCoords` |

Expression should be raw counts if `normalize: true` (the runner normalises); set `normalize: false` and `assay_name` to use a pre-normalised assay. Cell ids must match between expression columns and the coordinate id column (the runner intersects them and warns). For multi-sample data put a sample column in `metadata` and set `banksy.group` to its name.

Parameter guidance from the authors (README): single-cell-resolution technologies use `lambda = 0.2` for cell typing and `lambda = 0.8` (vignette: `k_geom = 30`, `npcs = 50`, `resolution = 0.6`) for domain segmentation; older Visium 55 µm spots use `lambda = 0.2`, `k_geom = 18` for domains. `use_agf: true` (azimuthal Gabor filters) requires `lazy: false`.

## Outputs (`outputs/banksy/<run_id>/`)

| file | content |
|---|---|
| `clusters.csv` | `cell_id` + one column per BANKSY clustering run, named by the package (`clust_M0_lam0.2_k50_res1.2`, `..._smooth` when smoothing is on) |
| `embedding_PCA_M0_lam<λ>.csv` | BANKSY PCA embedding (`npcs` columns) per lambda |
| `embedding_UMAP_M0_lam<λ>.csv` | UMAP of the BANKSY embedding (if `umap: true`) |
| `coordinates.csv` | the spatial coordinates used, after QC |
| `spe.rds` | the full `SpatialExperiment` with all BANKSY results (if `save_rds: true`) |
| `run_metadata.json` | package version, config, cells/genes, cluster counts, runtime |
| `session_info.txt` | R `sessionInfo()` |

## Test status

See the main `README.md` test report. Both example configs were run end-to-end on this machine.
