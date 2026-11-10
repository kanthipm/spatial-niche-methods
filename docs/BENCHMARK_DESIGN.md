# Benchmark design and process log

Three layers, each usable alone, glued by one input format and one output contract.

```
datasets/<name>/prepare.R     raw -> prepared sample folders         (layer 1, input contract: datasets/README.md)
<method>/run_<method>.*       YAML config -> outputs/<method>/<run>  (layer 2, one runner per method, authors' code)
benchmark/                    grid -> metrics -> ranked summary      (layer 3, see benchmark/README.md)
```

## Output contract (every runner)

```
outputs/<method>/<run_id>/
  labels.csv          cell_id, label           final per-cell label (niche / domain)
  coordinates.csv     cell_id, x, y            (BANKSY writes sdimx/sdimy; both accepted)
  embedding.csv       cell_id, <numeric...>    latent space used for clustering (omitted by label-only methods)
  run_metadata.json   method, run_id, status, runtime_sec, config, package versions, n_cells, label_column ...
  + the method's native outputs, untouched
```

`python scripts/check_outputs.py --all` verifies the contract for every run folder. `Rscript scripts/plot_labels.R
<run_dir>` draws the tissue map from it. Metrics (layer 3) will read only these files.

## Fairness rules (decided 2026-11-05)

- Raw integer counts in the prepared folders; each method normalises its own way (that is part of the method).
- Same cell set per dataset for every method: filtering happens in `prepare`, never in a runner, except each
  method's own documented QC (recorded in `run_metadata.json`).
- Neighbourhood scale per dataset in `dataset.yaml` (`k`, `radius_um`); runners take it from their config, which is
  generated per dataset so all methods see the same neighbourhood.
- Gene rule: all genes for targeted panels (Xenium, STARmap); top 3000 HVGs for whole-transcriptome (Visium).
- Equal resolution: a target number of niches per dataset (= number of reference labels where they exist; fixed,
  e.g. 8-10, on unlabelled data). Each method's resolution is tuned to hit it before scoring.
- Seeds: 3 per method x dataset for stability.

## Layer 3 (built 2026-11-07)

`benchmark/grid.yaml` lists datasets (target niche count, k) x methods x seeds; `run_grid.py` fills the per-method
templates (`benchmark/templates/`, authors' default training settings), writes one config per cell and runs the
cells one after another, skipping finished ones. `compute_metrics.py` reads only the contract files and writes one
row per run (ARI/NMI/AMI where reference labels exist, CHAOS, PAS, embedding silhouette, seed stability, runtime,
plus descriptive cell-type agreement). `aggregate.R` ranks per dataset x metric and averages ranks. The equal-
resolution rule is implemented inside the runners: `target_n_clusters` triggers a bisection on the clustering
resolution (`common/cluster_search.py`, R equivalent in BANKSY); methods with a direct cluster count get it set.
Not yet in: NicheCompass CAS/CLISIS/GCS/MLAMI/NASW, spatial connectivity, composition metrics, parameter / subsampling
robustness, peak memory, scaling.

### Two stages (decided 2026-11-08)

Region labels are anatomy, not niches, and the glioma samples have none. So the labelled public datasets (DLPFC, STARmap,
Xenium mouse brain replicates once labelled) serve **stage one**: compute the reference-label metrics (ARI, NMI, AMI,
Macro-F1, each with its own bias) and the label-free metrics on the same runs, and check with `benchmark/alignment.py`
which label-free metrics track all four. **Stage two** ranks methods on the glioma samples using only the label-free
metrics that passed, plus spatial organisation, robustness and cost. The label-free "downstream" metrics
(`benchmark/downstream_metrics.py`) ask whether the niches survive the next analysis step: does each niche have its own
marker genes (`marker_frac`, `marker_unique`), do niches explain known gene programs (`program_r2 (held-out program prediction)`, programs in
`benchmark/programs/`), do the same niches recur in the other samples (`repro_frac`, marker-set Jaccard). The STARmap
sub-regions (57) remain available as a finer direct check; they are not a downstream test.

Methodology rules added 2026-11-08 (Kanthi): (1) seeds / parameters of one method are correlated, so alignment uses
seed-averaged method x sample units, within-dataset correlation and leave-one-group-out validation (groups = datasets,
donors within DLPFC); (2) same niche count, otherwise the authors' defaults; (3) biological validity, spatial coherence,
stability and cost are separate dimensions, no single verdict rank; (4) coarse and fine labels both scored where
available (STARmap 13 / 57, `*_fine` metrics, fine-target grid entry); (5) held-out gene-program prediction from niche
membership (hypoxia, proliferation, immune, vascular; Neftel states on glioma) against cell-type and spatial kNN
baselines; (6) cross-sample matching by expression signature (Hungarian) and marker sets, never by niche id. Goal of
stage one: which label-free metrics best predict ground-truth agreement and downstream usefulness.

Standardised reconstruction (2026-11-08, Kanthi): besides the native labels, every run is re-clustered with one shared
pipeline (`benchmark/reconstruct.py`: Leiden on a kNN graph of the embedding, or of the label neighbourhood composition for
label-only methods, bisected to the target count). Both arms are scored; `<method>_std` rows sit next to the native rows.

## Testing

- Every runner has a smoke config on a small dataset (`config/*_example*.yaml`); `scripts/run_all_examples.ps1`.
- Every run folder passes `scripts/check_outputs.py`.
- The full grid runs on the cluster; locally each piece is proven on small data.

## Process log

| date | step | result |
|---|---|---|
| 2026-10-14 | BANKSY, GraphCompass, NicheCompass runners + envs; smoke tests | BANKSY, NicheCompass pass; GraphCompass portrait step too heavy for the dev laptop (see README) |
| 2026-10-27 | BANKSY on the lab Xenium Seurat objects (cluster) | blocked by R 4.2.2; fixed by the R 4.4.2 Apptainer image; `banksy/run_banksy_xenium_seurat.R` |
| 2026-11-05 | method set fixed (`METHODS.md`): + CellCharter, scNiche, GraphST, STAGATE, BASS, CytoCommunity, GraphSAGE baseline; GraphCompass dropped from comparison | |
| 2026-11-05 | GitHub repo, vendor as submodules | https://github.com/kanthipm/spatial-niche-methods |
| 2026-11-05 | layer 1: prepared format, `xenium_mouse_brain_10x` (local stand-in) and `xenium_glioma` (cluster) loaders, `prepared` input type in all runners | mouse brain: 248 genes x 36,553 cells prepared; BANKSY on it: 17 domains, 152 s |
| 2026-11-05 | output contract: labels.csv / embedding.csv + `check_outputs.py` + `plot_labels.R` | |
| 2026-11-05 | NicheCompass on prepared Xenium (smoke) | 15 niches, 5 min CPU |
| 2026-11-05 | CellCharter vendored (submodule v0.3.9), env, runner from the CosMx tutorial, smoke on prepared Xenium | 10 clusters (AutoK), 97 s |
| 2026-11-05 | STAGATE, GraphST, BASS, CytoCommunity, scNiche vendored (submodules) + envs + runners from the authors' tutorials; GraphSAGE baseline written; BANKSY lambda 0.2 pseudo cell types added to the Xenium stand-in | smoke runs of STAGATE (epoch 49/100), GraphST (clustering), BASS (MCMC), CytoCommunity (Step2), GraphSAGE were all killed by the Claude Code memory guard when run concurrently on the laptop: rerun one at a time. scNiche blocked locally (DGL wheels unreachable) |
| 2026-11-06 | STAGATE rerun alone: training OK, clustering crashed (scipy 1.15 / missing louvain) -> pinned, embedding saved before clustering; second run stopped by the laptop memory guard | decision: smoke tests and the benchmark run on the lab cluster, not the laptop. Added `scripts/cluster/` (env.sh, container Rscript wrapper, setup.sh, smoke.sbatch) and `scripts/run_smoke_tests.sh`; CytoCommunity honours `RSCRIPT`; scNiche setup on Linux uses PyPI dgl 2.1.0 + torch 2.2.2 |
| 2026-11-07 | layer 3: `benchmark/` grid runner, templates, metrics, aggregation; `target_n_clusters` resolution search in BANKSY / NicheCompass / STAGATE / GraphSAGE runners; scNiche honours `seed`; `xenium_glioma/dataset.yaml` | dry run: 27 configs for the mouse brain sample; metrics + ranking tested on the 4 finished local runs (BANKSY x2, NicheCompass, CellCharter) end to end; real grid to run on the cluster |
| 2026-11-07 | grid runner tested on the laptop with BANKSY seed 0 (target 10 niches, k_geom 15) | two fixes: Rscript located automatically on Windows; generated configs use absolute paths (BANKSY resolves relative paths against the config folder, Python runners against the repo root). The R resolution search hit exactly 10 clusters at resolution 0.1586; the run was then stopped by the laptop memory guard before writing outputs. Grid runs on the cluster |
| 2026-11-07 | datasets: `starmap_plus_mouse_cns` (from the local NicheCompass tutorial h5ad; 13 region labels + 57 sub-regions) and `dlpfc` (S3 h5 + HumanPilot positions/labels, microns from spot diameter) loaders; grid knobs for radius and HVG count; run index always covers the full grid | STARmap prepared (91,246 cells); DLPFC 151673 prepared (3,639 spots, 3,611 labelled, spot spacing 92 um); dry run 75 cells over 3 datasets |
| 2026-11-07 | first complete grid cell on a labelled dataset: BANKSY on DLPFC 151673 (seed 0) -> metrics -> ranking -> map | passed on the laptop in 201 s; ARI 0.358 / NMI 0.534 against the manual layers, 7 clusters hit exactly by the resolution search. compute_metrics takes dataset/sample/seed from the run index |
| 2026-11-08 | label-free downstream metrics (`downstream_metrics.py`: marker_frac / marker_unique / program_r2 (held-out program prediction) / repro_frac), Macro-F1, `alignment.py` (label-free vs all four accuracy metrics), two-stage design written down; all 12 DLPFC sections prepared; `run_grid.py --samples`; Xenium mouse brain loader extended to the three full replicate sections | downstream metrics run on the 5 local runs: BANKSY x DLPFC 151673 marker_frac 0.83, marker_unique 0.93, Macro-F1 0.437; on the 248-gene Xenium subset every niche has markers but marker_unique 0.03-0.33 (panel-size caveat). Laptop grid: BANKSY / STAGATE / GraphST / GraphSAGE / CellCharter on DLPFC 151507, 151669, 151673 x 3 seeds running one at a time |
| 2026-11-08 | standardised reconstruction arm; stage-one pipeline run end to end on the laptop DLPFC cells (BANKSY 9, STAGATE 5, both arms) | 10 units, one dataset: pipeline verified, values not yet interpretable. Env fixes: scikit-misc for seurat_v3 HVG; pynndescent<0.6 (0.7 returns csr_array, scanpy 1.11 neighbors fails on > 4k cells). GraphST / GraphSAGE / CellCharter DLPFC cells still running |
