# scNiche

| | |
|---|---|
| Paper | Qian, J., Shao, X., Bao, H. et al. *Identification and characterization of cell niches in tissue from spatial omics data at single-cell resolution.* Nat Commun 16 (2025). https://doi.org/10.1038/s41467-025-57029-9 |
| Official code | https://github.com/ZJUFanLab/scNiche |
| Vendored copy | `vendor/scNiche` (submodule, commit `98069f8`, 2025-08-11, v1.1.1) |
| Language | Python, torch + DGL |
| Tutorial followed | `vendor/scNiche/tutorial/tutorial_STARmap.ipynb` |
| License | `vendor/scNiche/LICENSE` |

scNiche builds three views per cell (own expression, neighbourhood cell-type composition, neighbourhood
expression), fuses them with a multi-view graph autoencoder, and clusters the embedding into a chosen number of
**niches**. It **requires cell-type labels** (the composition view), so on the glioma data it consumes the RCTD
`first_type` column.

## Run

```powershell
& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" scniche\run_scniche.R --config config\scniche_xenium_mouse_brain.yaml
```

Environment: Python 3.10, torch 2.3.1 CPU, `dgl` from https://data.dgl.ai/wheels/torch-2.3/repo.html, scanpy,
squidpy, scikit-misc, scikit-image, igraph, leidenalg, `pip install -e vendor/scNiche --no-deps`. (The authors pin
torch 1.12 + dgl 1.1 CUDA 11.3; DGL CPU wheels for torch 2.3 are the newest with Windows builds.)

## Inputs / parameters

`input.type: prepared` with a `cell_type` column; raw counts (normalised in the runner as in the tutorial).
`spatial_graph.k_cutoff` sets the neighbourhood (tutorial 30), `clustering.target_k` the number of niches
(kmeans, as in the tutorial, or leiden).

## Outputs (`outputs/scniche/<run_id>/`)

`labels.csv`, `embedding.csv` (X_scniche), `coordinates.csv`, `run_metadata.json`,
`native_results/{niche_composition_counts.csv, training_loss.csv}`.

## Test status

See the README test report.
