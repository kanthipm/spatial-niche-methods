#!/usr/bin/env Rscript
# 10x Xenium v1 mouse brain (248-gene panel) -> prepared/<sample> (see datasets/README.md).
#   Rscript datasets/xenium_mouse_brain_10x/prepare.R            # coronal subset (CTX + HP, ~36k cells) -> prepared/sample1 (smoke tests)
#   Rscript datasets/xenium_mouse_brain_10x/prepare.R 1 2 3      # full coronal replicate sections (MultiSection_1..3) -> prepared/rep1..3
# Raw files are downloaded once into data/xenium_mouse_brain_10x/raw/<name>/: <name>_cell_feature_matrix.tar.gz, <name>_cells.csv.gz.
# dataset.yaml lists rep1..3 when they exist (the benchmark samples), otherwise sample1.
suppressPackageStartupMessages({ library(Matrix); library(data.table); library(yaml) })

args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
root <- normalizePath(file.path(dirname(script), "..", ".."))
ds_dir <- file.path(root, "datasets", "xenium_mouse_brain_10x")
raw_root <- file.path(root, "data", "xenium_mouse_brain_10x", "raw")
sections <- if (length(args)) args else "subset"

src <- function(sec) {
  if (sec == "subset") list(name = "Xenium_V1_FF_Mouse_Brain_Coronal_Subset_CTX_HP", sample = "sample1")
  else list(name = sprintf("Xenium_V1_FF_Mouse_Brain_MultiSection_%s", sec), sample = paste0("rep", sec))
}

prepare <- function(sec) {
  s <- src(sec)
  base_url <- sprintf("https://cf.10xgenomics.com/samples/xenium/1.0.2/%s/%s", s$name, s$name)
  raw <- file.path(raw_root, s$name); out <- file.path(ds_dir, "prepared", s$sample)
  dir.create(raw, recursive = TRUE, showWarnings = FALSE); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  get <- function(suffix) {
    f <- file.path(raw, paste0(s$name, "_", suffix))
    if (!file.exists(f)) { message("downloading ", s$name, "_", suffix); download.file(paste0(base_url, "_", suffix), f, mode = "wb", quiet = TRUE) }
    f
  }
  tgz <- get("cell_feature_matrix.tar.gz"); cells_gz <- get("cells.csv.gz")
  if (!file.exists(file.path(raw, "cell_feature_matrix", "matrix.mtx.gz"))) untar(tgz, exdir = raw)

  m <- readMM(file.path(raw, "cell_feature_matrix", "matrix.mtx.gz"))
  feat <- fread(file.path(raw, "cell_feature_matrix", "features.tsv.gz"), header = FALSE)
  bc <- fread(file.path(raw, "cell_feature_matrix", "barcodes.tsv.gz"), header = FALSE)[[1]]
  keep_genes <- feat$V3 == "Gene Expression"
  m <- as(m[keep_genes, ], "CsparseMatrix"); dimnames(m) <- list(feat$V2[keep_genes], as.character(bc))
  message(sprintf("%s: %d genes x %d cells (dropped %d control features)", s$sample, nrow(m), ncol(m), sum(!keep_genes)))

  cells <- fread(cells_gz)
  cells[, cell_id := as.character(cell_id)]
  cells <- cells[match(colnames(m), cell_id)]
  stopifnot(!anyNA(cells$cell_id))
  ok <- colSums(m) > 0 & !is.na(cells$x_centroid) & !is.na(cells$y_centroid)
  m <- m[, ok]; cells <- cells[ok]
  m <- m[rowSums(m) > 0, ]
  message(sprintf("after filtering: %d genes x %d cells", nrow(m), ncol(m)))

  meta <- data.table(cell_id = cells$cell_id, x = cells$x_centroid, y = cells$y_centroid, sample_id = s$sample,
                     total_counts = cells$transcript_counts, cell_area = cells$cell_area, nucleus_area = cells$nucleus_area)
  old <- file.path(out, "cells.csv")
  if (file.exists(old)) {                       # keep a cell_type column added by add_cell_types.R
    prev <- fread(old, colClasses = c(cell_id = "character"))
    if ("cell_type" %in% names(prev)) meta[, cell_type := prev$cell_type[match(cell_id, prev$cell_id)]]
  }
  writeMM(m, file.path(out, "counts.mtx"))
  writeLines(rownames(m), file.path(out, "genes.tsv"))
  writeLines(colnames(m), file.path(out, "cells.tsv"))
  fwrite(meta, old)
  message("wrote ", out)
}
for (sec in sections) prepare(sec)

# dataset.yaml: the replicate sections when present, else the subset
reps <- paste0("rep", 1:3)
have <- reps[file.exists(file.path(ds_dir, "prepared", reps, "counts.mtx"))]
samples <- if (length(have)) have else "sample1"
has_ct <- all(vapply(samples, function(s) "cell_type" %in% names(fread(file.path(ds_dir, "prepared", s, "cells.csv"), nrows = 1)), logical(1)))
write_yaml(list(
  name = "xenium_mouse_brain_10x", technology = "Xenium v1 (248-gene mouse brain panel)", species = "mouse",
  source = "https://cf.10xgenomics.com/samples/xenium/1.0.2/Xenium_V1_FF_Mouse_Brain_MultiSection_{1,2,3} (full coronal replicates); _Coronal_Subset_CTX_HP = prepared/sample1 (smoke tests only)",
  coordinate_units = "micron",
  samples = lapply(samples, function(s) list(id = s, path = paste0("datasets/xenium_mouse_brain_10x/prepared/", s))),
  neighbourhood = list(k = 15, radius_um = 50, note = "single-cell imaging; use kNN k=15 or 50 um radius"),
  genes = "all (targeted panel)", cell_type_column = if (has_ct) "cell_type" else NULL, reference_label_column = NULL,
  cell_type_source = if (has_ct) "BANKSY lambda=0.2 leiden clusters (pseudo cell types, test use only)" else NULL
), file.path(ds_dir, "dataset.yaml"))
message("dataset.yaml samples: ", paste(samples, collapse = ", "), if (has_ct) " (with cell_type)" else " (no cell_type column: CytoCommunity / scNiche skipped)")
