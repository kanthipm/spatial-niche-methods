# GraphSAGE baseline

Not a published spatial-transcriptomics method. GraphSAGE (Hamilton, Ying & Leskovec, NeurIPS 2017) is a
general graph neural network layer; this runner is a minimal graph auto-encoder built from PyTorch Geometric's
`SAGEConv` on the spatial KNN graph, trained to reconstruct normalised expression, with Leiden on the embedding.
Its role in the benchmark is a **baseline**: how much do the published methods add over a generic GNN on the same
graph and features. It is our code (`graphsage/run_graphsage.py`, ~100 lines), not an author's implementation.

## Run

```powershell
& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" graphsage\run_graphsage.R --config config\graphsage_xenium_mouse_brain.yaml
```

Environment: reuses `envs/stagate` (torch 2.6 CPU + torch_geometric + scanpy); set `GRAPHSAGE_PYTHON` to use another.

## Parameters

`spatial_graph.k` (KNN per sample), `training.{hidden, latent, epochs, lr}`, `clustering.resolution`.
`preprocess.n_top_genes: null` uses all genes (panels).

## Outputs (`outputs/graphsage/<run_id>/`)

`labels.csv`, `embedding.csv` (latent), `coordinates.csv`, `run_metadata.json`, `native_results/training_loss.csv`.

## Test status

See the README test report.
