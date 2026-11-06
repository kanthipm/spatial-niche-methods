# CellCharter

| | |
|---|---|
| Paper | Varrone, M., Tavernari, D., Santamaria-Martínez, A., Walsh, L.A., Ciriello, G. *CellCharter reveals spatial cell niches associated with tissue remodeling and cell plasticity.* Nat Genet 56, 74–84 (2024). https://doi.org/10.1038/s41588-023-01588-4 |
| Official code | https://github.com/CSOgroup/cellcharter (PyPI `cellcharter`) |
| Vendored copy | `vendor/cellcharter` (submodule), v0.3.9 |
| Language | Python >= 3.12; scvi-tools (transcriptomics), torchgmm, squidpy, spatialdata |
| Tutorial followed | `vendor/cellcharter/docs/notebooks/cosmx_human_nsclc.ipynb` |
| License | BSD-3 (`vendor/cellcharter/LICENSE`) |

CellCharter identifies **niches** by (1) embedding cells with scVI (batch = sample), (2) aggregating each cell's
embedding with its 1..n-hop spatial neighbours (`cc.gr.aggregate_neighbors`), (3) Gaussian-mixture clustering
(`cc.tl.Cluster`), with `cc.tl.ClusterAutoK` choosing the number of clusters by stability across runs. It is
built for multiple samples at once.

## Run

```powershell
& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" cellcharter\run_cellcharter.R --config config\cellcharter_xenium_mouse_brain.yaml
# or directly:
envs\cellcharter\Scripts\python.exe cellcharter\run_cellcharter.py --config config\cellcharter_xenium_mouse_brain.yaml
```

Environment: `uv venv envs/cellcharter --python 3.12` then `uv pip install -e "vendor/cellcharter[transcriptomics]" pyyaml`
(torch CPU from PyPI; for CUDA install torch first from the PyTorch index).

## Inputs

`input.type: prepared` (datasets/README.md), `h5ad` or `csv`. Raw counts required (scVI). `sample_key` column
drives both the scVI batch and the per-sample spatial graphs. `clustering.n_clusters_fixed` bypasses AutoK for the
equal-resolution benchmark rule.

## Outputs (`outputs/cellcharter/<run_id>/`)

`labels.csv`, `embedding.csv` (X_cellcharter, the aggregated features), `coordinates.csv`, `run_metadata.json`
(incl. `best_k`), `native_results/{embedding_scvi.csv, autok_stability.csv/.png, cluster_composition_counts.csv}`.

## Test status

Passed on this machine: `config/cellcharter_xenium_mouse_brain.yaml` (8,000-cell subsample of the prepared Xenium mouse brain, scVI 30 epochs, ClusterAutoK 2-10 with 3 runs) in 97 s, best k = 10; outputs pass `scripts/check_outputs.py`. Not tested: full-size run, multi-sample, GPU.
