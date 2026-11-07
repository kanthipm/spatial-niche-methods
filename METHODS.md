# Benchmark method set

Status 2026-11-05. GraphCompass is kept in the repo (runnable wrappers) but is **not** part of the comparison:
it compares spatial organisation between samples and does not label cells. All nine methods below are vendored
(submodules under `vendor/`), have their own environment, a config-driven runner writing the output contract, and a
smoke config on the prepared Xenium mouse brain sample; test results are in the README test report.

| method | official code | paper | language / stack | input | output | cell-type labels | multi-sample |
|---|---|---|---|---|---|---|---|
| BANKSY | [prabhakarlab/Banksy](https://github.com/prabhakarlab/Banksy) (`devel`, v1.9.5) | Singhal et al., Nat Genet 2024 | R (Rcpp); Seurat path via SeuratWrappers `RunBanksy` | expression + coordinates | cell-type clusters (lambda 0.2) or domains (lambda 0.8), embedding | not used | yes (`group`) |
| NicheCompass | [Lotfollahi-lab/nichecompass](https://github.com/Lotfollahi-lab/nichecompass) (v0.3.3) | Birk et al., Nat Genet 2025 | Python, torch + PyG | raw counts + coordinates + gene programs (OmniPath/NicheNet/MEBOCOST) | niches, gene-program embedding, differential GP tests | only for its benchmarking metrics | yes |
| CellCharter | [CSOgroup/cellcharter](https://github.com/CSOgroup/cellcharter) | Varrone et al., Nat Genet 2024 | Python, scvi-tools | counts + coordinates | niches (neighbourhood-aggregated embedding + GMM, cluster number chosen by stability) | not used | yes |
| scNiche | [ZJUFanLab/scNiche](https://github.com/ZJUFanLab/scNiche) | Qian et al., Nat Commun 2025 | Python, torch | expression + coordinates + cell-type labels | niches (multi-view graph autoencoder) + characterisation | **required input** | per sample; batch mode |
| GraphST | [JinmiaoChenLab/GraphST](https://github.com/JinmiaoChenLab/GraphST) | Long et al., Nat Commun 2023 | Python, torch; mclust via rpy2 for clustering | expression + coordinates | domains, embedding (also integration, deconvolution) | not used | multi-slice integration |
| STAGATE | [QIFEIDKN/STAGATE_pyG](https://github.com/QIFEIDKN/STAGATE_pyG) | Dong & Zhang, Nat Commun 2022 | Python, PyG | expression + coordinates | domains (graph attention autoencoder), embedding | not used (cell-type-aware module missing in PyG version) | batch training only |
| BASS | [zhengli09/BASS](https://github.com/zhengli09/BASS) | Li & Zhou, Genome Biol 2022 | R (Rcpp/Armadillo) | expression + coordinates; number of cell types C and domains R fixed in advance | cell types **and** domains jointly (Bayesian) | not used | yes |
| CytoCommunity | [tanlabcode/CytoCommunity](https://github.com/tanlabcode/CytoCommunity) | Hu et al., Nat Methods 2024 | Python, PyG | cell-type labels + coordinates only (no expression) | tissue cellular neighbourhoods; unsupervised or condition-supervised | **the only input** | per sample; supervised mode across conditions |
| GraphSAGE baseline | none (architecture, Hamilton et al. 2017); PyG `SAGEConv` | – | Python, PyG | expression + spatial kNN graph | embedding -> Leiden | not used | per sample |

GraphSAGE is not a published spatial method. It is included as a plain baseline (SAGEConv autoencoder on the
spatial kNN graph, Leiden on the embedding) to measure what the published methods add over a generic GNN.

## Consequences for the benchmark

- **scNiche and CytoCommunity consume the RCTD `first_type` labels**, so on the glioma data their results depend on
  RCTD quality, and cell-type agreement metrics are not applicable to them (labels are their input).
- **BASS needs C and R up front**, which fits the equal-resolution rule (same target number of niches per dataset).
- **Environments**: NicheCompass, STAGATE, CytoCommunity, scNiche all need torch + PyG at possibly different
  versions; CellCharter needs scvi-tools; GraphST (and STAGATE tutorials) call R `mclust` through rpy2. One uv
  environment per method, as for the existing two.

## Metric compatibility (preliminary)

| metric group | BANKSY | NicheCompass | CellCharter | scNiche | GraphST | STAGATE | BASS | CytoCommunity | GraphSAGE |
|---|---|---|---|---|---|---|---|---|---|
| A. label agreement (ARI/NMI/AMI, on DLPFC / STARmap labels) | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| B. spatial organisation (CHAOS, PAS, GCS, MLAMI) | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| C. cell-type composition (CAS, CLISIS, composition entropy vs `first_type`) | yes | yes | yes | n/a (input) | yes | yes | yes | n/a (input) | yes |
| D. robustness (seeds, subsampling, Jaccard) | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| E. runtime / memory | yes | yes (GPU) | yes (GPU) | yes (GPU) | yes (GPU) | yes (GPU) | yes | yes (GPU) | yes (GPU) |
| sub-region recovery (fine-level ARI; marker enrichment of sub-niches) | yes | yes | yes | yes | yes | yes | yes (R) | yes | yes |

Embedding-based metrics (GCS, MLAMI, CAS, CLISIS, NASW from `nichecompass.benchmarking`) need a latent space;
BASS and CytoCommunity output labels only, so for them those metrics are computed on label-derived one-hot
neighbourhood vectors or marked n/a. To be settled when the metrics module is built.

## Datasets (planned)

| dataset | role | niche labels |
|---|---|---|
| DLPFC (12 Visium sections, spatialLIBD) - `datasets/dlpfc` | accuracy, standard benchmark | yes (layers) |
| STARmap PLUS mouse CNS (NicheCompass tutorial data) - `datasets/starmap_plus_mouse_cns` | accuracy on imaging data, hierarchical region labels | yes (13 regions, 57 sub-regions) |
| 4 glioma Xenium 5K samples (lab data) | target; label-free metrics, composition vs `first_type`, sub-region recovery | no |
| simulated (optional) | exact truth, sensitivity to niche size / noise | exact |

Aggregation: rank methods within each dataset x metric, average ranks (SDMBench style); report per-dataset tables.
