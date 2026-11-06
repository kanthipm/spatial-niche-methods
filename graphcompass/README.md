# GraphCompass

| | |
|---|---|
| Paper | Ali, M., Kuijs, M., Hediyeh-zadeh, S. et al. *GraphCompass: spatial metrics for differential analyses of cell organization across conditions.* Bioinformatics 40 (Suppl 1), i548–i557 (2024). https://doi.org/10.1093/bioinformatics/btae242 |
| Official code | https://github.com/theislab/graphcompass (PyPI `graphcompass`) |
| Vendored copy | `vendor/graphcompass`, `main` commit `8bdd09b` (2025-04-11), version 0.2.5 |
| Language | Python (`requires-python >=3.9,<3.12`, `numpy<2`), built on squidpy / AnnData |
| Tutorials | `vendor/graphcompass/notebooks/` (tutorial: `tutorials/MIBITOF_breast_cancer.ipynb`) |
| License | BSD (`vendor/graphcompass/LICENSE`) |

GraphCompass **compares spatial organisation between samples and conditions**. It does not cluster cells
or assign niches. It needs: several samples (`library_key`), a cell-type label per cell (`cluster_key`),
one condition per sample (`condition_key`) and coordinates in `obsm["spatial"]`.

## What the runner does

`graphcompass/run_graphcompass.py` (launched from R by `graphcompass/run_graphcompass.R`) reproduces the
tutorial notebook with the authors' functions:

| level | authors' function | result key in `adata.uns` | exported file (`native_results/`) |
|---|---|---|---|
| spatial graphs + per-sample neighbourhood enrichment | `gc.tl.utils._calculate_graph` (squidpy `spatial_neighbors` + `nhood_enrichment`) | `<cluster>_<library>_nhood_enrichment` | `nhood_enrichment/zscore_<sample>.csv`, `count_<sample>.csv` |
| entire graph | `gc.tl.wlkernel.compare_conditions` | `wl_kernel.wasserstein_distance` | `wl_kernel_wasserstein_distance.csv` (sample x sample; smaller = more similar) |
| entire graph | `gc.tl.filtration_curves.compare_conditions` | `filtration_curves` | `filtration_curves.csv`, `filtration_curve_thresholds.csv` |
| cell-type-specific subgraphs | `gc.tl.distance.compare_conditions` (`portrait` or `diffusion`) | `pairwise_similarities` | `pairwise_similarities_<method>.csv` (sample pair x cell type, with conditions added) |
| cellular neighbourhoods | authors' notebook code (`cellular_neighborhoods/01_*`, `02_*_python`) | – | `nhood_enrichment_zscore_wide.csv` (samples x cell-type pairs), `nhood_glm_coefficients.csv`, `nhood_glm_summary.txt` |

Plots are produced with `gc.pl.*.compare_conditions` into `figures/`. The AnnData with all results is written
to `adata_with_results.h5ad`, and `run_metadata.json` records versions, parameters and any step that failed
(a failing step does not abort the others; `status` becomes `partial`).

## Run

```powershell
& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" graphcompass\run_graphcompass.R --config config\graphcompass_example.yaml
# or directly:
envs\graphcompass\Scripts\python.exe graphcompass\run_graphcompass.py --config config\graphcompass_example.yaml
```

The example uses the authors' MIBI-TOF breast cancer dataset (`gc.datasets.mibitof_breast_cancer()`,
69,672 cells x 59 markers, 240 MB, downloaded once to `data/graphcompass/`). `filter.max_samples: 8`
keeps the smoke test short; set it to `null` for the full 67-sample tutorial.

## Inputs for your data

`input.type: h5ad` (AnnData with `obsm["spatial"]` and the three obs columns) or `input.type: csv`
(expression + coordinates + metadata CSVs; metadata must contain the library, cell-type and condition
columns). Set `keys.*` to your column names, `spatial_graph` to the squidpy neighbour definition suited to
the technology (`{coord_type: generic, delaunay: true}` for imaging data, `{coord_type: grid, n_neighs: 6}`
for Visium), and `preprocess` to `false` if the matrix is already normalised. The GLM step needs a
`reference_condition`; `subject_key` lets several samples share a patient.

## Test status

Partially run on this machine (`config/graphcompass_example.yaml`, 8 samples, two attempts): graphs, neighbourhood enrichment, WL kernel and filtration curves completed and were exported; both attempts were stopped by the Claude Code harness for low memory during the portrait step (17/23 cell types done on the second), so the portrait export, GLM, plots and h5ad steps are unverified. `config/graphcompass_example_quick.yaml` is a lighter variant (4 samples, 3 cell types) to verify those steps quickly. See the main README test report.
