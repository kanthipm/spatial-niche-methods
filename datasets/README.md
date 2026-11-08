# Datasets

Each dataset has a `prepare.R` (or `.py`) that turns the raw download / lab object into one **prepared sample
folder per sample**. Every method runner reads this format via `input: {type: prepared, path: <sample folder>}`
(or `paths: [<folder>, ...]` for multi-sample runs), so no runner ever touches a raw format.

## Prepared sample folder

```
datasets/<dataset>/prepared/<sample_id>/
  counts.mtx     Matrix Market, genes x cells, raw integer counts (never normalised)
  genes.tsv      one gene symbol per line, same order as counts.mtx rows, no header
  cells.tsv      one cell id per line, same order as counts.mtx columns, no header
  cells.csv      header row; columns: cell_id, x, y, sample_id  + optional cell_type, reference_label, and any
                 other per-cell metadata. Same cells and order as cells.tsv. x/y in microns where known.
```

`datasets/<dataset>/dataset.yaml` describes the whole dataset: technology, species, sample list, the spatial
neighbourhood scale every method should use (`neighbourhood.k`, `radius_um` or `radius` in the data's own units),
the gene rule (`n_top_genes`, absent = all genes), and which columns hold cell types / reference labels. The grid
(`benchmark/run_grid.py`) reads these to fill every method's config.

Rules applied by every `prepare` script:
- drop cells with zero counts or missing coordinates; drop genes with zero counts across all cells
- keep control probes / blank codewords out of `counts.mtx` (Xenium: feature type `Gene Expression` only)
- cell-type column (if any): consistent names, empty levels dropped; Xenium glioma: RCTD singlets only
- nothing else: no normalisation, no gene selection, no coordinate transforms

| dataset | source | role | cell types | reference labels |
|---|---|---|---|---|
| `xenium_mouse_brain_10x` | 10x public Xenium v1 mouse brain, 248 genes: three full coronal replicate sections (`prepare.R 1 2 3` -> rep1..3, the benchmark samples; cross-sample reproducibility) plus the CTX + HP subset (`prepare.R` -> sample1, 36,602 cells, smoke tests) | Xenium stand-in, label-free metrics | pseudo (BANKSY clusters, `add_cell_types.R`, sample1 only so far) | none |
| `xenium_glioma` | lab Xenium 5K SPLIT Seurat objects (cluster paths in `prepare.R`) | target data | `first_type` (RCTD) | none |
| `starmap_plus_mouse_cns` | STARmap PLUS mouse CNS batch 1 (Shi et al. 2023; the NicheCompass tutorial h5ad), 1,022 genes x 91,246 cells; `prepare.py` | accuracy on imaging data | `Main_molecular_cell_type` (26) | `Main_molecular_tissue_region` (13); `sub_region` (57) for sub-region recovery |
| `dlpfc` | 12 Visium sections, Maynard et al. 2021 (h5 from the spatialLIBD S3 bucket, positions + manual layer labels from LieberInstitute/HumanPilot); `prepare.py [--samples ...]` | accuracy, standard benchmark | none | cortical layers L1-L6 + WM (5 or 7 per section); unlabelled spots kept with an empty label |
