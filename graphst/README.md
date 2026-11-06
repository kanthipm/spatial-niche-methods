# GraphST

| | |
|---|---|
| Paper | Long, Y., Ang, K.S., Li, M. et al. *Spatially informed clustering, integration, and deconvolution of spatial transcriptomics with GraphST.* Nat Commun 14, 1155 (2023). https://doi.org/10.1038/s41467-023-36796-3 |
| Official code | https://github.com/JinmiaoChenLab/GraphST (PyPI `GraphST`) |
| Vendored copy | `vendor/GraphST` (submodule, commit `d62b0b7`, 2024-03-19) |
| Language | Python, torch; optional R `mclust` via rpy2 for the default clustering |
| Workflow followed | `GraphST.GraphST(adata, ...).train()` + `GraphST.utils.clustering()` as in the authors' tutorials (https://deepst-tutorials.readthedocs.io/) |
| License | MIT (`vendor/GraphST/LICENSE.md`) |

GraphST learns an embedding with graph self-supervised contrastive learning on a KNN spatial graph, then clusters it
into **spatial domains**, searching the Leiden/Louvain resolution that yields the requested number of clusters.

## Run

```powershell
& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" graphst\run_graphst.R --config config\graphst_xenium_mouse_brain.yaml
```

Environment: Python 3.10, torch 2.6.0 CPU, `pip install -e vendor/GraphST`, scanpy, scikit-misc, igraph, leidenalg,
louvain, `numpy<2` (the authors pin Python 3.8 / torch 1.8; the code runs unchanged on this stack).

## Notes and deviations

- **Memory is O(n^2)**: `construct_interaction[_KNN]` and the encoder hold dense `n_cells x n_cells` matrices.
  36k cells need ~10 GB per copy. The smoke config subsamples to 5,000 cells; full Xenium samples need a big-memory
  node or per-region splitting.
- `datatype: Slide` (KNN graph + sparse encoder) is the authors' setting for single-cell imaging / Stereo-seq;
  `10X` is for Visium and adds label refinement.
- Clustering uses the authors' `clustering()` with `leiden` or `louvain`; the default `mclust` needs R through rpy2
  and is not used here.
- HVG selection (seurat_v3, 3000) is applied only when the data has more than 3000 genes.

## Outputs (`outputs/graphst/<run_id>/`)

`labels.csv`, `embedding.csv` (64-d), `coordinates.csv`, `run_metadata.json`,
`native_results/{embedding_pca20.csv, domain_composition_counts.csv}`.

## Test status

See the README test report.
