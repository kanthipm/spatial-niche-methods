# Layer 3: grid, metrics, ranking

```
benchmark/grid.yaml          datasets x methods x seeds, target niche count and neighbourhood k per dataset
benchmark/methods.yaml       where each runner's config keeps seed / target_n / k / cell-type knobs
benchmark/templates/*.yaml   per-method benchmark settings (authors' default training, no subsampling)
benchmark/run_grid.py        writes benchmark/configs/<dataset>/<method>__<sample>__s<seed>.yaml, runs them one at a time
benchmark/compute_metrics.py one row per run from the output contract files -> results/metrics.csv
benchmark/aggregate.R        ranks per dataset x metric, mean ranks -> results/summary.md, ranks_heatmap.png
```

## Run

```bash
python benchmark/run_grid.py --dry-run                 # generate configs, write results/runs.csv, run nothing
python benchmark/run_grid.py                           # run every missing cell (skips finished ones; --force reruns)
python benchmark/run_grid.py --methods banksy --seeds 0 # subset
python benchmark/compute_metrics.py                    # grid runs listed in results/runs.csv (--all: every outputs/ run)
Rscript benchmark/aggregate.R
```

Python: any env with pandas, scipy, scikit-learn, pyyaml (`envs/stagate` or `envs/graphcompass`). On the cluster set
`RSCRIPT` (see `scripts/cluster/env.sh`) so the runners' R launchers run inside the container.

## What the grid sets per run (fairness rules, docs/BENCHMARK_DESIGN.md)

- `input.path` = the prepared sample; no subsampling (grid `overrides` can add one, e.g. GraphST's dense adjacency).
- seed (3 per cell: 0, 1, 2); methods without a seed knob are noted in `methods.yaml`.
- target niche count: `n_niches` per dataset, or `reference` = number of reference labels. Methods with a direct
  count (CellCharter, GraphST, BASS R, CytoCommunity, scNiche) get it set; resolution-based methods (BANKSY,
  NicheCompass, STAGATE, GraphSAGE) get `target_n_clusters`, a bisection on the Leiden/Louvain resolution inside the
  runner (`common/cluster_search.py`; BANKSY in R).
- neighbourhood size k where the method takes one (BANKSY k_geom, NicheCompass, CytoCommunity, scNiche,
  GraphSAGE); STAGATE keeps its radius net, CellCharter its Delaunay graph, GraphST / BASS their own defaults
  (authors' graph construction is part of the method).
- radius for radius-graph methods (STAGATE) from `dataset.yaml` (`radius_um`, or `radius` in the data's units: STARmap's
  radius is calibrated to ~28 neighbours per cell, what 50 um gives on Xenium); number of HVGs (`n_top_genes`, 3000 for
  whole-transcriptome DLPFC) for methods with an HVG step (STAGATE, GraphST, BASS, GraphSAGE).
- cell-type column passed to methods that use it; CytoCommunity and scNiche are skipped on datasets without one;
  BASS gets C = number of cell types.

## Metrics (`compute_metrics.py`)

| metric | needs | direction |
|---|---|---|
| ari, nmi, ami | `reference_label` in cells.csv | higher |
| chaos (mean within-cluster 1-NN distance, z-scored coordinates) | coordinates | lower |
| pas (fraction of cells disagreeing with >= 6 of 10 spatial neighbours) | coordinates | lower |
| emb_silhouette (labels in the method's own embedding, 5000 cells) | embedding.csv | higher |
| stability_ari (mean pairwise ARI across seeds, same sample) | >= 2 seeds | higher |
| runtime_sec | run_metadata.json | lower |
| ct_ari, ct_entropy, n_clusters, cluster_balance | descriptive, not ranked | - |

NicheCompass's benchmarking metrics (CAS, CLISIS, GCS, MLAMI, NASW) are not computed yet; they need an AnnData with
the spatial graph and the latent space, which the contract files can rebuild (todo). Sub-region recovery (fine-level
labels, marker enrichment of sub-niches) is also still to be added.

## Aggregation (`aggregate.R`)

Mean over seeds and samples per method x dataset, rank within each dataset x metric (1 = best, ties averaged),
then mean rank per method overall and per metric group (accuracy, spatial, embedding, robustness, cost).
A method that did not run on a dataset simply has no rank there; `n_runs` in `per_dataset.csv` shows coverage.
