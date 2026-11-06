# STAGATE

| | |
|---|---|
| Paper | Dong, K., Zhang, S. *Deciphering spatial domains from spatially resolved transcriptomics with an adaptive graph attention auto-encoder.* Nat Commun 13, 1739 (2022). https://doi.org/10.1038/s41467-022-29439-6 |
| Official code | https://github.com/QIFEIDKN/STAGATE_pyG (PyTorch Geometric version; the original is TensorFlow 1) |
| Vendored copy | `vendor/STAGATE_pyG` (submodule, commit `ae1158c`, 2023-11-10) |
| Language | Python, torch + torch_geometric |
| Tutorial followed | https://stagate.readthedocs.io/en/latest/T7_pyG.html (Slide-seqV2, pyG) |
| License | MIT (`vendor/STAGATE_pyG/LICENSE`) |

STAGATE learns a low-dimensional embedding with a graph attention auto-encoder over a spatial neighbour network
(radius or KNN), then clusters the embedding into **spatial domains**. The pyG version has no cell-type-aware
module and no multi-section integration beyond batch training, so the runner is one sample per run.

## Run

```powershell
& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" stagate\run_stagate.R --config config\stagate_xenium_mouse_brain.yaml
# or: envs\stagate\Scripts\python.exe stagate\run_stagate.py --config config\stagate_xenium_mouse_brain.yaml
```

Environment (`scripts/setup_python_envs.*`): Python 3.10, torch 2.6.0 CPU + pyg_lib/torch_scatter/torch_sparse
CPU wheels, `pip install -e vendor/STAGATE_pyG`, scanpy, igraph, leidenalg, `numpy<2`.

## Inputs / parameters

`input.type: prepared | h5ad | csv`, raw counts. `preprocess.n_top_genes: null` uses all genes (targeted panels),
`3000` reproduces the tutorial for whole-transcriptome data. `spatial_net.rad_cutoff` is in the coordinate units
(microns for Xenium); `k_cutoff` switches to KNN. `training.n_epochs` default 1000 (tutorial). Clustering:
`louvain` (tutorial) or `leiden`, with `resolution` as the resolution dial; mclust is not used (needs R via rpy2).

## Outputs (`outputs/stagate/<run_id>/`)

`labels.csv`, `embedding.csv` (30-d STAGATE), `coordinates.csv`, `run_metadata.json`,
`native_results/{spatial_net_edges.csv, domain_composition_counts.csv, umap.csv}`.

## Test status

See the README test report.
