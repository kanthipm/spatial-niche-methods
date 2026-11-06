# spatial-niche-methods

Ready-to-run setups of three spatial-transcriptomics methods using the authors' official implementations:

| method | what it does | official code (vendored in `vendor/`) | language | entry point |
|---|---|---|---|---|
| **BANKSY** | spatially-aware cell typing and tissue-domain segmentation (clusters per cell/spot) | [prabhakarlab/Banksy](https://github.com/prabhakarlab/Banksy) `devel` @ `77dcbf4`, v1.9.5 | R | `banksy/run_banksy.R` |
| **GraphCompass** | differential analysis of spatial organisation *between samples/conditions* (no per-cell clusters) | [theislab/graphcompass](https://github.com/theislab/graphcompass) `main` @ `8bdd09b`, v0.2.5 | Python 3.11 | `graphcompass/run_graphcompass.R` -> `run_graphcompass.py` |
| **CellCharter** | niches from scVI embedding + spatial neighbourhood aggregation + GMM, cluster number by stability | [CSOgroup/cellcharter](https://github.com/CSOgroup/cellcharter) v0.3.9 | Python 3.12 (scvi-tools) | `cellcharter/run_cellcharter.R` -> `run_cellcharter.py` |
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
& $R datasets\xenium_mouse_brain_10x\prepare.R                                   # prepared Xenium sample (downloads ~15 MB)
& $R banksy\run_banksy.R             --config config\banksy_xenium_mouse_brain.yaml
& $R nichecompass\run_nichecompass.R --config config\nichecompass_xenium_mouse_brain.yaml
& $R cellcharter\run_cellcharter.R   --config config\cellcharter_xenium_mouse_brain.yaml
& envs\graphcompass\Scripts\python.exe scripts\check_outputs.py --all               # output contract check
```

Add `--run_id <name>` to write to a different output folder. Every run writes
`outputs/<method>/<run_id>/run_metadata.json` (versions, config, status, runtime).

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

Run the two Python examples one at a time on a 16 GB machine; the GraphCompass portrait step is the memory- and time-hungry part. Not tested here: GPU training, NicheNet gene programs (large Zenodo download; `nichenet: false` in the smoke
test), the full 67-sample GraphCompass tutorial, the Linux/macOS setup script, BANKSY `use_agf: true`.
