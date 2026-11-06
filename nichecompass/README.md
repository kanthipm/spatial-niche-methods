# NicheCompass

| | |
|---|---|
| Paper | Birk, S., Bonafonte-Pardàs, I., Feriz, A.M. et al. *Quantitative characterization of cell niches in spatially resolved omics data.* Nat Genet (2025). https://doi.org/10.1038/s41588-025-02120-6 |
| Official code | https://github.com/Lotfollahi-lab/nichecompass (PyPI `nichecompass`), docs https://nichecompass.readthedocs.io |
| Vendored copy | `vendor/nichecompass`, `main` commit `5bf7d2a0` (2026-05-15), version 0.3.3 |
| Language | Python 3.10 (docs), PyTorch + PyTorch Geometric + torch_scatter/torch_sparse; GPU recommended |
| Tutorials | `vendor/nichecompass/docs/tutorials/notebooks/` (single sample, sample integration, reference mapping, multimodal) |
| License | BSD-3 (`vendor/nichecompass/LICENSE`) |

## What the runner does

`nichecompass/run_nichecompass.py` (launched from R by `nichecompass/run_nichecompass.R`) follows the
single-sample tutorial step by step with the package's own functions:

1. Load AnnData (tutorial STARmap PLUS data, your `.h5ad`, or CSVs) and validate raw counts, coordinates, keys.
2. Build the prior gene-program (GP) mask: `extract_gp_dict_from_omnipath_lr_interactions` (OmniPath API
   download, cached in `data/nichecompass/gene_programs/`), optionally
   `extract_gp_dict_from_nichenet_lrt_interactions` (Zenodo download, hundreds of MB), and
   `extract_gp_dict_from_mebocost_ms_interactions` (bundled files); combined with `filter_and_combine_gp_dict_gps_v2`.
3. `squidpy.gr.spatial_neighbors` kNN graph (`n_neighbors`, symmetrised; per sample when `sample_key` has several values).
4. `add_gps_from_gp_dict_to_adata`, then `NicheCompass(...)` and `model.train(...)` with the tutorial hyper-parameters
   (all exposed in the config; `model.cat_covariates_keys: [sample_id]` switches on the sample-integration setup).
5. `scanpy` neighbours / UMAP / Leiden on the latent GP space = niches; `model.run_differential_gp_tests` one-vs-rest.
6. `model.save(...)` and CSV exports.

No pretrained model is used; every run trains from scratch. Nothing of the model is re-implemented.

## Run

```powershell
& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" nichecompass\run_nichecompass.R --config config\nichecompass_example.yaml
# or directly:
envs\nichecompass\Scripts\python.exe nichecompass\run_nichecompass.py --config config\nichecompass_example.yaml
```

The example downloads the tutorial's `starmap_plus_mouse_cns_batch1.h5ad` (123 MB, Google Drive via `gdown`)
to `data/nichecompass/spatial_omics/`, subsamples 4,000 cells and trains 8 epochs on CPU. That is a pipeline
check only; `config/nichecompass_template.yaml` holds the tutorial values (400 epochs, all cells).

## Inputs for your data

- `input.type: h5ad`: raw integer counts in `layers["counts"]` (or set `counts_layer: null` to use `X`),
  coordinates in `obsm["spatial"]`, gene symbols as `var_names`, optional cell-type and sample columns in `obs`.
- `input.type: csv`: expression (raw counts), coordinates and metadata CSVs as for the other methods.
- `species`: `mouse` or `human` (selects the gene-program databases and ortholog mapping).
- Gene programs are matched to your genes by symbol; targeted panels keep only GPs with >= `min_genes_per_gp` genes present.

## Outputs (`outputs/nichecompass/<run_id>/`)

| file | content |
|---|---|
| `niches.csv` | `cell_id`, `niche` (Leiden cluster of the latent GP space), cell type and sample columns if given |
| `latent_active_gps.csv` | cell x active-GP latent scores (`model.get_latent_representation(only_active_gps=True)`) |
| `active_gp_names.csv` | names of the active GPs |
| `umap.csv`, `coordinates.csv` | UMAP of the latent space; spatial coordinates |
| `gp_summary.csv` | `model.get_gp_summary()`: genes, importances and activity per GP |
| `niche_composition_counts.csv` | niche x cell-type counts (when a cell-type column is given) |
| `differential_gp_tests.csv`, `enriched_gps.csv` | one-vs-rest differential GP test results (log Bayes factor) |
| `model/` | `model_params.pt`, `attr.pkl`, `var_names.csv`, `adata.h5ad`: reload with `NicheCompass.load(dir_path=..., adata_file_name="adata.h5ad")` |
| `run_metadata.json` | versions, device, config, counts, runtime |

## Test status

Smoke test (4,000 cells, 8 epochs, CPU) ran end-to-end on this machine with `config/nichecompass_example.yaml`: 12 niches, 185 active GPs, all outputs listed above were produced. See the main README test report.
