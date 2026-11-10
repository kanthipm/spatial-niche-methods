# Layer 3: grid, metrics, ranking

```
benchmark/grid.yaml          datasets x methods x seeds, target niche count and neighbourhood k per dataset
benchmark/methods.yaml       where each runner's config keeps seed / target_n / k / cell-type knobs
benchmark/templates/*.yaml   per-method benchmark settings (authors' default training, no subsampling)
benchmark/run_grid.py        writes benchmark/configs/<dataset>/<method>__<sample>__s<seed>.yaml, runs them one at a time
benchmark/compute_metrics.py one row per run from the output contract files -> results/metrics.csv
benchmark/reconstruct.py     standardised reconstruction: one shared clusterer on every run -> outputs/<method>_std/<run_id>/
benchmark/downstream_metrics.py label-free metrics from labels + prepared counts -> results/downstream.csv, markers/, programs/
benchmark/alignment.py       stage one: label-free metrics vs reference-label metrics on labelled runs -> results/alignment.md
benchmark/aggregate.R        ranks per dataset x metric, mean ranks -> results/summary.md, ranks_heatmap.png
benchmark/programs/*.yaml    gene programs for program_r2 (held-out program prediction) (glioma.yaml: Neftel states, hypoxia, proliferation, immune, vascular)
```

## Run

```bash
python benchmark/run_grid.py --dry-run                 # generate configs, write results/runs.csv, run nothing
python benchmark/run_grid.py                           # run every missing cell (skips finished ones; --force reruns)
python benchmark/run_grid.py --methods banksy --seeds 0 # subset
python benchmark/reconstruct.py                        # standardised labels for every finished run (same selection flags)
python benchmark/compute_metrics.py                    # grid runs listed in results/runs.csv (--all: every outputs/ run)
python benchmark/downstream_metrics.py                 # same selection; needs scanpy (envs/stagate) and the prepared counts
python benchmark/alignment.py                          # labelled runs only
Rscript benchmark/aggregate.R                          # joins downstream.csv when present
```

`--samples 151673 ...` restricts `run_grid.py` to given samples (with `--methods`, `--datasets`, `--seeds`).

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
  whole-transcriptome DLPFC) for methods with an HVG step (STAGATE, GraphST, BASS, GraphSAGE, NicheCompass; BANKSY and CellCharter still see all genes, to be unified).
- cell-type column passed to methods that use it; CytoCommunity and scNiche are skipped on datasets without one;
  BASS gets C = number of cell types.

## Methodology rules

1. Seeds and parameter settings of one method are correlated, not independent runs: `alignment.py` averages seeds
   into one unit per method x sample, correlates within dataset, and validates with leave-one-group-out prediction
   (groups = datasets, and donors within DLPFC via `sample_groups` in dataset.yaml).
2. Methods are compared at the same niche count (`target_n` per dataset) but otherwise keep the authors' default
   configuration (templates in `benchmark/templates/`).
3. Evaluation dimensions stay separate in `aggregate.R`: accuracy (reference labels), accuracy_fine, biological
   (label-free validity), spatial, robustness, cost. The pooled mean rank is reported for reference only.
4. Where a dataset has two label levels (STARmap: 13 regions, 57 sub-regions) every run is scored against both
   (`*_fine` columns) and the grid has a second entry targeting the fine level (`starmap_plus_mouse_cns_fine`).
5. Biological usefulness is tested as held-out prediction of gene-program scores from niche membership, against a
   cell-type baseline and a spatial kNN baseline (`program_r2_*`, `program_gain_*`), not just agreement with ARI.
6. Reproducibility matches niches across samples by signature (one-to-one Hungarian on z-scored expression centroids,
   plus marker-set Jaccard), never by niche id.
7. Two reconstruction arms. *Native*: the regions as each method delivers them (its own clusterer, count forced to the
   target). *Standardised* (`reconstruct.py`, rows named `<method>_std`): the same clusterer for everyone, Leiden on a
   k = 15 kNN graph of the method's embedding, resolution bisected to the target; methods without an embedding (BASS,
   CytoCommunity) are clustered on the neighbourhood composition of their labels over the 15 nearest cells. The native arm
   evaluates the method as published, the standardised arm its representation alone; the gap shows what the method's own
   clustering step adds. First DLPFC result: BANKSY native ARI 0.37-0.44 vs standardised 0.29-0.34, so BANKSY's own
   clustering is part of its accuracy.

## Two kinds of test

Region labels (DLPFC layers, STARmap regions) are the only answer key the field has, and they are anatomy, not niches:
a method can find a real niche that cuts across regions and be punished for it. So the labelled datasets serve stage one,
checking which label-free metrics move with the reference-label metrics (`alignment.py`, against all four of ari / nmi /
ami / macro_f1 since each has a bias: ARI favours big regions, Macro-F1 weights every region equally). Stage two, the glioma
samples (no labels), ranks methods on the label-free metrics that passed stage one plus spatial, robustness and cost.

## Metrics (`compute_metrics.py`)

| metric | needs | direction |
|---|---|---|
| ari, nmi, ami | `reference_label` in cells.csv | higher |
| macro_f1 (clusters matched one-to-one to labels by Hungarian assignment, unweighted mean F1 over labels) | `reference_label` | higher |
| chaos (mean within-cluster 1-NN distance, z-scored coordinates) | coordinates | lower |
| pas (fraction of cells disagreeing with >= 6 of 10 spatial neighbours) | coordinates | lower |
| emb_silhouette (labels in the method's own embedding, 5000 cells) | embedding.csv | higher |
| stability_ari (mean pairwise ARI across seeds, same sample) | >= 2 seeds | higher |
| runtime_sec | run_metadata.json | lower |
| ct_ari, ct_entropy, n_clusters, cluster_balance | descriptive, not ranked | - |

## Label-free "downstream" metrics (`downstream_metrics.py`)

Do the niches survive the next analysis step? Computed from `labels.csv` plus the prepared `counts.mtx` (log-normalised);
niches under 20 cells are not tested, runs over 100k cells are subsampled for the DE test.

| metric | question | how | direction |
|---|---|---|---|
| marker_frac | does each niche have its own genes? | one-vs-rest Wilcoxon per niche; marker = padj < 0.01, log2FC > 1, expressed in >= 20% of the niche; fraction of niches with >= 5 markers | higher |
| marker_unique | are the markers specific? | mean fraction of a niche's markers found in no other niche of the run (small panels share markers: 248-gene Xenium ~0.1, DLPFC ~0.9) | higher |
| program_r2_niche | are the niches useful for predicting biology? | per-cell `sc.tl.score_genes` for each program in the dataset's `programs` yaml (glioma.yaml: Neftel states, hypoxia, proliferation, immune, vascular; human_generic.yaml: the last four, for DLPFC); cells split 50/50, niche means fitted on one half predict the other half; R2, mean over programs | higher |
| program_r2_celltype, program_r2_spatial | baselines on the same split | cell-type means (when a cell_type column exists); kNN regression (k = 15) on coordinates | - |
| program_gain_celltype, program_gain_spatial | what the niches add over the baselines | r2_niche minus baseline | higher |
| repro_corr | do the same niches appear in the other samples? | niche signature = mean log expression z-scored per gene across the run's niches; one-to-one Hungarian matching between samples (same method, seed); mean matched Pearson r | higher |
| repro_frac, repro_jaccard | marker-set view of the same question | top-50 marker set per niche; best Jaccard with the niches of each other sample; fraction >= 0.25 and mean | higher |
| markers_median | markers per niche | descriptive | - |

Per-run marker tables land in `results/markers/<method>__<run_id>.csv`, program scores in `results/programs/`.

Caveat: the methods clustered on expression that includes the program genes, so program R2 is not leak-free; the
cell-type and spatial baselines are there to show what the niches add beyond what any expression grouping or any
smooth spatial field would give.

Not computed yet: NicheCompass's CAS / CLISIS / GCS / MLAMI / NASW (need the spatial graph + latent space), spatial
connectivity, composition metrics (cell-type cosine, CNMI, neighbourhood enrichment; descriptive only, since CytoCommunity
and scNiche take cell types as input), parameter stability, Jaccard under subsampling, peak memory, scaling.

## Stage one analysis (`alignment.py`)

Units = method x sample, seeds averaged. Within-dataset Spearman rho of every label-free metric with every accuracy
metric (ari, nmi, ami, macro_f1, and *_fine), pooled as the unit-weighted mean across datasets; then leave-one-group-out
ridge regression of each accuracy metric on all label-free metrics, scored by Spearman rho on the held-out group.
Output: `results/alignment.md`, `alignment.csv`, `alignment_heldout.csv`.

## Aggregation (`aggregate.R`)

Mean over seeds and samples per method x dataset, rank within each dataset x metric (1 = best, ties averaged),
then mean rank per method overall and per metric group (accuracy, spatial, embedding, robustness, cost).
A method that did not run on a dataset simply has no rank there; `n_runs` in `per_dataset.csv` shows coverage.
