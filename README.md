# spatial-niche-methods

Ready-to-run setups of three spatial-transcriptomics methods using the authors' official implementations:

| method | what it does | official code (vendored in `vendor/`) | language | entry point |
|---|---|---|---|---|
| **BANKSY** | spatially-aware cell typing and tissue-domain segmentation (clusters per cell/spot) | [prabhakarlab/Banksy](https://github.com/prabhakarlab/Banksy) `devel` @ `77dcbf4`, v1.9.5 | R | `banksy/run_banksy.R` |
| **GraphCompass** | differential analysis of spatial organisation *between samples/conditions* (no per-cell clusters) | [theislab/graphcompass](https://github.com/theislab/graphcompass) `main` @ `8bdd09b`, v0.2.5 | Python 3.11 | `graphcompass/run_graphcompass.R` -> `run_graphcompass.py` |
| **CellCharter** | niches from scVI embedding + spatial neighbourhood aggregation + GMM, cluster number by stability | [CSOgroup/cellcharter](https://github.com/CSOgroup/cellcharter) v0.3.9 | Python 3.12 (scvi-tools) | `cellcharter/run_cellcharter.R` -> `run_cellcharter.py` |
| **STAGATE** | spatial domains via graph attention auto-encoder on a radius/KNN net | [QIFEIDKN/STAGATE_pyG](https://github.com/QIFEIDKN/STAGATE_pyG) `ae1158c` | Python 3.10 (torch + PyG) | `stagate/run_stagate.R` -> `run_stagate.py` |
| **GraphST** | spatial domains via graph self-supervised contrastive learning (dense n x n adjacency: O(n^2) memory) | [JinmiaoChenLab/GraphST](https://github.com/JinmiaoChenLab/GraphST) `d62b0b7` | Python 3.10 (torch) | `graphst/run_graphst.R` -> `run_graphst.py` |
| **BASS** | Bayesian joint cell typing + domain detection, multi-sample; C and R fixed in advance | [zhengli09/BASS](https://github.com/zhengli09/BASS) v1.1.0.17 | R (Rcpp) | `bass/run_bass.R` |
| **CytoCommunity** | tissue cellular neighbourhoods from cell-type labels + coordinates (no expression); GraphConv + MinCut pooling, ensemble by majority vote | [tanlabcode/CytoCommunity](https://github.com/tanlabcode/CytoCommunity) `13bd3e6` | Python 3.10 (torch + PyG) + R diceR | `cytocommunity/run_cytocommunity.R` -> `run_cytocommunity.py` |
| **scNiche** | niches from a multi-view graph autoencoder (own expression, neighbour cell-type composition, neighbour expression); needs cell-type labels | [ZJUFanLab/scNiche](https://github.com/ZJUFanLab/scNiche) `98069f8` | Python 3.10 (torch + DGL) | `scniche/run_scniche.R` -> `run_scniche.py` |
| **GraphSAGE baseline** | our minimal SAGEConv graph auto-encoder on the spatial KNN graph + Leiden (baseline, not a published method) | `graphsage/run_graphsage.py` | Python (reuses `envs/stagate`) | `graphsage/run_graphsage.R` |
| **NicheCompass** | niche identification via interpretable gene-program embeddings (graph VAE) | [Lotfollahi-lab/nichecompass](https://github.com/Lotfollahi-lab/nichecompass) `main` @ `5bf7d2a0`, v0.3.3 | Python 3.10 (PyTorch/PyG) | `nichecompass/run_nichecompass.R` -> `run_nichecompass.py` |

Method set and benchmark plan: `METHODS.md`. Every entry point is an R script that reads a YAML config. The two Python methods are run in their own
isolated virtual environments (`envs/graphcompass`, `envs/nichecompass`); the R launcher
(`common/run_python_method.R`) just calls that environment's interpreter with the config. The runners only
orchestrate the authors' own functions, in the order used by their README / tutorial notebooks, and write
standard CSV outputs next to the native results. Method details, inputs and outputs: `banksy/README.md`,
`graphcompass/README.md`, `nichecompass/README.md`.

## Layout

```
banksy/            run_banksy.R (config runner), run_banksy_seurat_example.R, run_banksy_xenium_seurat.R (cluster), authors' quick start / domain scripts, README.md
graphcompass/      run_graphcompass.R, run_graphcompass.py, README.md
nichecompass/      run_nichecompass.R, run_nichecompass.py, README.md
cellcharter/       run_cellcharter.R, run_cellcharter.py, README.md
stagate/ graphst/ scniche/ cytocommunity/ graphsage/   same layout (R launcher -> python runner, README.md)
bass/              run_bass.R (native R), README.md
benchmark/         grid.yaml, templates/, run_grid.py, compute_metrics.py, aggregate.R (layer 3, see benchmark/README.md)
docs/              BENCHMARK_DESIGN.md (layers, output contract, fairness rules, process log)
common/            run_python_method.R (R -> venv launcher), anndata_io.py (config, CSV -> AnnData)
config/            *_example.yaml (tested smoke tests), *_template.yaml (fill in for your data)
datasets/          prepare scripts + prepared sample folders (datasets/README.md: the common input format)
scripts/           setup_r.R, setup_python_envs.ps1 / .sh, make_example_csv.R
vendor/            the official repositories as git submodules, pinned to the tested commits (unmodified)
envs/              Python virtual environments (created by setup, not versioned)
data/              downloaded example data and gene-program caches (not versioned)
outputs/<method>/<run_id>/   results of each run
logs/              logs of the setup and test runs done on this machine
```

## Setup (what was done on this machine, Windows 11)

Prerequisites: R >= 4.4 (here 4.6.1), Rtools for the R version (installed with
`winget install --id RProject.Rtools`; Rtools 4.5 serves R 4.5 and 4.6), any Python 3 with pip, git.

```powershell
git clone --recurse-submodules https://github.com/kanthipm/spatial-niche-methods   # vendor/* are git submodules
# (if already cloned without them: git submodule update --init)
& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" scripts\setup_r.R                     # Banksy + Bioconductor deps
powershell -ExecutionPolicy Bypass -File scripts\setup_python_envs.ps1               # two uv venvs
```

`scripts/setup_python_envs.ps1` installs `uv`, creates `envs/graphcompass` (Python 3.11, `pip install -e
vendor/graphcompass`) and `envs/nichecompass` (Python 3.10, torch 2.6.0 CPU + pyg_lib/torch_scatter/torch_sparse
CPU wheels, `pip install -e vendor/nichecompass`, plus `squidpy`, `gdown`, `pyyaml`, `igraph`, `leidenalg`). For a GPU machine replace the
torch/PyG lines with the CUDA index URLs from `vendor/nichecompass/docs/installation.md`.

## Run the examples

```powershell
$R = "C:\Program Files\R\R-4.6.1\bin\Rscript.exe"
& $R banksy\run_banksy.R             --config config\banksy_example.yaml        # bundled hippocampus data, ~1 min
& $R scripts\make_example_csv.R                                                # writes data/example_csv/* (CSV format demo)
& $R banksy\run_banksy.R             --config config\banksy_example_csv.yaml    # same data via CSV, domain mode
& $R banksy\run_banksy_seurat_example.R                                        # Seurat object -> SeuratWrappers::RunBanksy (lazy), domain mode
& $R graphcompass\run_graphcompass.R --config config\graphcompass_example_quick.yaml  # MIBI-TOF, 4 samples, 3 cell types, downloads 240 MB
& $R graphcompass\run_graphcompass.R --config config\graphcompass_example.yaml        # 8 samples; portrait step ~1 h on 4 cores
& $R nichecompass\run_nichecompass.R --config config\nichecompass_example.yaml  # STARmap subset, 8 epochs CPU, downloads 123 MB
& $R datasets\xenium_mouse_brain_10x\prepare.R                                   # Xenium CTX+HP subset -> prepared/sample1 (downloads ~15 MB); `prepare.R 1 2 3` = full replicate sections (~60 MB each)
& $R banksy\run_banksy.R             --config config\banksy_xenium_mouse_brain.yaml
& $R nichecompass\run_nichecompass.R --config config\nichecompass_xenium_mouse_brain.yaml
& $R cellcharter\run_cellcharter.R   --config config\cellcharter_xenium_mouse_brain.yaml
& $R stagate\run_stagate.R           --config config\stagate_xenium_mouse_brain.yaml
& $R graphst\run_graphst.R           --config config\graphst_xenium_mouse_brain.yaml
& $R bass\run_bass.R                 --config config\bass_xenium_mouse_brain.yaml
& $R banksy\run_banksy.R             --config config\banksy_xenium_mouse_brain_celltypes.yaml   # pseudo cell types for the next two
& $R datasets\xenium_mouse_brain_10x\add_cell_types.R
& $R cytocommunity\run_cytocommunity.R --config config\cytocommunity_xenium_mouse_brain.yaml
& $R scniche\run_scniche.R           --config config\scniche_xenium_mouse_brain.yaml           # needs DGL (see scniche/README.md)
& $R graphsage\run_graphsage.R       --config config\graphsage_xenium_mouse_brain.yaml
& envs\graphcompass\Scripts\python.exe scripts\check_outputs.py --all               # output contract check
```

Add `--run_id <name>` to write to a different output folder. Every run writes
`outputs/<method>/<run_id>/run_metadata.json` (versions, config, status, runtime).

## Running on the cluster (Linux, SLURM, Apptainer)

The laptop runs out of memory on the full-size smoke tests and has no DGL wheel for scNiche, so the full set
runs on the lab cluster. Untested as of 2026-11-06; the scripts are written to fail loudly at the first problem.

```bash
git clone --recurse-submodules https://github.com/kanthipm/spatial-niche-methods.git
cd spatial-niche-methods
# 1. point SIF at the R 4.4.2 image (the OnDemand Apptainer form lists it; or: find / -name 'ondemand_bioconductor-4.4.2.sif' 2>/dev/null)
nano scripts/cluster/env.sh
# 2. one-time setup on the login node: uv + Python envs, R packages into ~/R/bioc-4.4.2 (30-60 min)
bash scripts/cluster/setup.sh
# 3. smoke-test all nine methods on the public Xenium sample as a batch job (edit partition/account in the file)
sbatch scripts/cluster/smoke.sbatch
tail -f logs/smoke_<jobid>.out        # per-method logs in outputs/smoke_logs/
# 4. full benchmark grid (benchmark/grid.yaml) + metrics + ranking; resubmit to continue after a time-out
sbatch scripts/cluster/grid.sbatch
```

`scripts/cluster/Rscript` runs R inside the container; every R step and CytoCommunity's Step3 use it through the
`RSCRIPT` variable. Python envs live outside the container (uv downloads its own interpreters). To run a single
method: `source scripts/cluster/env.sh; $RSCRIPT stagate/run_stagate.R --config config/stagate_xenium_mouse_brain.yaml`.
The glioma loader (`datasets/xenium_glioma/prepare.R`) also runs there: `$RSCRIPT datasets/xenium_glioma/prepare.R`.

## Running on your own data

1. Copy the matching `config/*_template.yaml`, set `input` paths and column names, adjust parameters.
2. Preferred: a prepared sample folder (`datasets/README.md`), `input: {type: prepared, path: ...}`; `datasets/xenium_glioma/prepare.R` builds them from the lab Seurat objects. Also supported: `csv` = expression matrix CSV (genes x cells; first column gene names,
   header = cell ids) + coordinates CSV (`cell_id, x, y[, z]`) + optional metadata CSV (`cell_id` + sample /
   cell type / condition columns). BANKSY also reads Matrix Market triplets and `SpatialExperiment` `.rds`;
   the Python methods also read `.h5ad` (AnnData with `obsm["spatial"]`). `data/example_csv/` shows the CSV layout.
3. Requirements that differ per method:
   - BANKSY: counts (normalised by the runner) or a pre-normalised assay; multi-sample via `banksy.group`.
   - GraphCompass: several samples, one condition per sample, cell-type labels per cell (it compares samples; it does not cluster).
   - NicheCompass: raw integer counts, gene symbols, `species` mouse/human; GPU strongly recommended for full training.
4. Run the same command as above with your config.

## Test report (this machine, 2026-10-14)

| step | result |
|---|---|
| Clone three official repos | done (commits above) |
| Rtools 4.5 via winget, `R CMD INSTALL vendor/Banksy` (devel 1.9.5) | done, package loads |
| BANKSY `config/banksy_example.yaml` (bundled hippocampus, lambda 0/0.2, leiden) | **passed**, 72 s, outputs in `outputs/banksy/hippocampus_example` |
| BANKSY `banksy/run_banksy_seurat_example.R` (Seurat object, `SeuratWrappers::RunBanksy(lazy = TRUE)`, lambda 0.8, k_geom 30, 50 PCs, Louvain res 0.5; needs `remotes::install_github('satijalab/seurat-wrappers')` + `R.utils`) | **passed**, ~1 min, 23 clusters, outputs in `outputs/banksy/seurat_example` |
| BANKSY `config/banksy_xenium_mouse_brain.yaml` (prepared 10x Xenium mouse brain subset, 248 genes, lambda 0.8, k_geom 30, 50 PCs, leiden 0.5 + smoothing) | **passed**, 152 s, 33,988 cells after QC, 17 domains (`outputs/banksy/xenium_mouse_brain_domains`) |
| BANKSY `config/banksy_example_csv.yaml` (CSV input, lambda 0.8, smoothing, group) | **passed**, 35 s, 10,205 cells, 9 domains, cell ids preserved (`outputs/banksy/hippocampus_csv_domains`) |
| GraphCompass env (Python 3.11, numpy 1.26, squidpy 1.6.5) | done; needed `setuptools<81` (pkg_resources) and `pyarrow<19` (numpy 1.x) on top of the package's own dependencies |
| GraphCompass `config/graphcompass_example.yaml` (8 MIBI-TOF samples) | **partially verified, twice**: data download, validation, spatial graphs + per-sample neighbourhood enrichment, WL kernel (8x8 distance matrix) and filtration curves ran and were exported to `outputs/graphcompass/mibitof_example/native_results/`. Both attempts were then stopped by the Claude Code harness for low system memory during `gc.tl.distance.compare_conditions` (portrait; the package hard-codes 4 joblib workers of ~350 MB each, and the second attempt had reached 17 of 23 cell types after ~45 min of compute). The portrait export, neighbourhood GLM, plots, h5ad and `run_metadata.json` are therefore **not verified**. To finish it, run it from a normal terminal (outside Claude Code, which kills background jobs under memory pressure) with other applications closed: `Rscript graphcompass/run_graphcompass.R --config config/graphcompass_example.yaml`, or first try the lighter `config/graphcompass_example_quick.yaml` (4 samples, 3 cell types). |
| NicheCompass `config/nichecompass_xenium_mouse_brain.yaml` (prepared Xenium, 4,000 cells, 8 epochs CPU, k=15 graph) | **passed**, 5 min, 15 niches, contract check ok |
| CellCharter env (Python 3.12, cellcharter 0.3.9, scvi-tools 1.5.2, torch 2.15 CPU) | done |
| CellCharter `config/cellcharter_xenium_mouse_brain.yaml` (prepared Xenium, 8,000 cells, scVI 30 epochs, AutoK 2-10, 3 runs) | **passed**, 97 s, best k = 10 (stability still rising at 10; widen the range for real runs), contract check ok |
| STAGATE env (Python 3.10, torch 2.6 CPU, PyG 2.8) | done, imports OK |
| STAGATE `config/stagate_xenium_mouse_brain.yaml` (36,553 cells, radius 50 um net = 27.8 neighbours/cell, 100 epochs CPU) | **not completed on this laptop** (2026-11-06): run 1 trained in 24 min, then clustering failed (scipy 1.15 removed `getnnz` used by scanpy; `louvain` package missing) -> fixed: `scipy<1.15` + `louvain` pinned in the setup scripts, runner now saves `embedding.csv` before clustering. Run 2 (alone) was stopped by the Claude Code memory guard (~5 GB free on a 16 GB laptop). Runs on the cluster (`scripts/cluster/`) |
| GraphST env (Python 3.10, torch 2.6 CPU, POT) | done, imports OK |
| GraphST `config/graphst_xenium_mouse_brain.yaml` (5,000-cell subsample, 100 epochs) | **interrupted**: training finished (embedding 5000 x 248 in 2.5 min); stopped during the authors' Leiden resolution search for 10 clusters (same memory stop). Rerun alone |
| BASS install (vendor/BASS 1.1.0.17 + SPARK, GIGrvg, harmony, label.switching, diceR) | done |
| BASS `config/bass_xenium_mouse_brain.yaml` (8,000 cells, C=15, R=10, burnin 500, nsample 1000) | **interrupted** during MCMC (same memory stop). Rerun alone |
| CytoCommunity env (torch 2.6 CPU + PyG) | done; runner also needs `anndata`/`pyyaml` (added to setup) |
| CytoCommunity `config/cytocommunity_xenium_mouse_brain.yaml` (36,553 cells, 25 pseudo cell types, KNN 30, 10 TCNs, 3 runs x 300 epochs) | **interrupted**: Step1 graph built (1.2 M edges); stopped in Step2 training (same memory stop). Rerun alone |
| scNiche env | **blocked on this machine**: DGL has no Windows wheels on PyPI and https://data.dgl.ai (the only Windows wheel source) is unreachable here (TLS handshake fails). Runner written from the STARmap tutorial, untested. On Linux `uv pip install dgl` works |
| GraphSAGE baseline `config/graphsage_xenium_mouse_brain.yaml` | **interrupted** at start (same memory stop). Rerun alone |
| BANKSY `config/banksy_xenium_mouse_brain_celltypes.yaml` (lambda 0.2 cell typing, all 36,553 cells) + `add_cell_types.R` | **passed**, 193 s, 25 clusters written as pseudo `cell_type` for scNiche / CytoCommunity tests |
| Stage-one pipeline end to end on the laptop DLPFC runs: `reconstruct.py` (18 standardised runs, Leiden on own kNN graph) -> `compute_metrics.py` (36 rows, native + `_std`) -> `downstream_metrics.py` -> `alignment.py` | **passed**: 10 seed-averaged units from 28 labelled runs (BANKSY, STAGATE, both arms); alignment table written, held-out block waits for >= 5 units per donor group. Too few units to read the correlations yet. Finding on the way: BANKSY native ARI 0.39 vs standardised 0.30 (its own clusterer helps); STAGATE's first DLPFC cells failed until `scikit-misc` was installed; scanpy neighbors on > 4k cells needs `pynndescent<0.6` |
| `benchmark/downstream_metrics.py --all` (label-free: markers per niche, uniqueness, cross-sample Jaccard; program eta2 where a programs yaml is set) on the 5 local runs | **passed**: BANKSY x DLPFC 151673: 6/7 niches with >= 5 markers, 93% of markers unique to one niche; 248-gene Xenium runs: all niches have markers, 3-33% unique. `compute_metrics.py` gained Macro-F1 (0.437 on that DLPFC run); `alignment.py` waits for >= 5 labelled runs |
| Grid cell BANKSY x DLPFC 151673 x seed 0 via `benchmark/run_grid.py` (target 7 layers, k_geom 6) | **passed**, 201 s: resolution search -> 0.487 (7 clusters); `compute_metrics.py`: ARI 0.358, NMI 0.534, CHAOS 0.060, PAS 0.007; `aggregate.R` and `plot_labels.R` run on it |
| NicheCompass env (Python 3.10, torch 2.6.0+cpu, PyG 2.8.1, torch_sparse/scatter CPU wheels) | done, imports OK |
| NicheCompass `config/nichecompass_example.yaml` (4,000 cells, 8 epochs, CPU) | **passed** (third attempt, run alone): 100 prior GPs (OmniPath + MEBOCOST), 185 active GPs, 12 niches, differential GP tests, model saved, all CSVs in `outputs/nichecompass/starmap_smoke_test/`. Total 36 min on this machine (an earlier attempt trained the same 8 epochs in 61 s before being killed, so the slow run reflects memory pressure, not the method). Two earlier attempts were stopped: once by the harness for low memory while GraphCompass ran concurrently, once because scanpy Leiden needs `igraph`/`leidenalg` (now installed by the setup script). |

Issues found and handled (details in the method READMEs and the runner source):

- GraphCompass' dataset URL (`figshare.com/ndownloader/...`) is behind an AWS WAF challenge for non-browser
  clients (HTTP 202, empty file). The runner downloads from `ndownloader.figshare.com`, which redirects to S3.
- NicheCompass 0.3.3 saves the OmniPath network with `index=False` but reloads it with `index_col=0`, and rows
  without gene symbols become NaN after the CSV round-trip and crash the loader. The runner rewrites the cache
  once so that later offline runs work.
- NicheCompass' trainer prints unicode progress bars; on Windows the R launcher sets `PYTHONUTF8=1`.
- R's `yaml` reader turns bare `y`/`n` into booleans (YAML 1.1); the BANKSY runner keeps them as strings so
  coordinate columns named `y` work. Quote them in configs anyway.

Run the examples ONE AT A TIME on a 16 GB machine (five concurrent smoke runs exhausted memory and were killed on 2026-11-05); the GraphCompass portrait step is the memory- and time-hungry part. Not tested here: GPU training, NicheNet gene programs (large Zenodo download; `nichenet: false` in the smoke
test), the full 67-sample GraphCompass tutorial, the Linux/macOS setup script, BANKSY `use_agf: true`.
