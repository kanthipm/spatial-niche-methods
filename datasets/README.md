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
neighbourhood scale every method should use, the gene rule, and which columns hold cell types / reference labels.

Rules applied by every `prepare` script:
- drop cells with zero counts or missing coordinates; drop genes with zero counts across all cells
- keep control probes / blank codewords out of `counts.mtx` (Xenium: feature type `Gene Expression` only)
- cell-type column (if any): consistent names, empty levels dropped; Xenium glioma: RCTD singlets only
- nothing else: no normalisation, no gene selection, no coordinate transforms

| dataset | source | role | cell types | reference labels |
|---|---|---|---|---|
| `xenium_mouse_brain_10x` | 10x public Xenium v1 mouse brain coronal subset (CTX + HP), 248 genes, 36,602 cells | local development stand-in for Xenium | none | none |
| `xenium_glioma` | lab Xenium 5K SPLIT Seurat objects (cluster paths in `prepare.R`) | target data | `first_type` (RCTD) | none |
