#!/usr/bin/env Rscript
# 10x Xenium v1 mouse brain coronal subset (CTX + HP) -> prepared/sample1 (see datasets/README.md).
# Raw files (downloaded once into data/xenium_mouse_brain_10x/raw/):
#   <base>_cell_feature_matrix.tar.gz  (matrix.mtx.gz, features.tsv.gz, barcodes.tsv.gz)
#   <base>_cells.csv.gz                (cell_id, x_centroid, y_centroid in microns, ...)
suppressPackageStartupMessages({ library(Matrix); library(data.table); library(yaml) })

args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
root <- if (length(args)) normalizePath(args[1]) else normalizePath(file.path(dirname(script), "..", ".."))  # repo root
base_url <- "https://cf.10xgenomics.com/samples/xenium/1.0.2/Xenium_V1_FF_Mouse_Brain_Coronal_Subset_CTX_HP/Xenium_V1_FF_Mouse_Brain_Coronal_Subset_CTX_HP"
raw <- file.path(root, "data", "xenium_mouse_brain_10x", "raw")
out <- file.path(root, "datasets", "xenium_mouse_brain_10x", "prepared", "sample1")
dir.create(raw, recursive = TRUE, showWarnings = FALSE); dir.create(out, recursive = TRUE, showWarnings = FALSE)

get <- function(suffix) {
  f <- file.path(raw, paste0("Xenium_V1_FF_Mouse_Brain_Coronal_Subset_CTX_HP_", suffix))
  if (!file.exists(f)) { message("downloading ", suffix); download.file(paste0(base_url, "_", suffix), f, mode = "wb", quiet = TRUE) }
  f
}
tgz <- get("cell_feature_matrix.tar.gz"); cells_gz <- get("cells.csv.gz")
if (!file.exists(file.path(raw, "cell_feature_matrix", "matrix.mtx.gz"))) untar(tgz, exdir = raw)

m <- readMM(file.path(raw, "cell_feature_matrix", "matrix.mtx.gz"))
feat <- fread(file.path(raw, "cell_feature_matrix", "features.tsv.gz"), header = FALSE)
bc <- fread(file.path(raw, "cell_feature_matrix", "barcodes.tsv.gz"), header = FALSE)[[1]]
keep_genes <- feat$V3 == "Gene Expression"
m <- as(m[keep_genes, ], "CsparseMatrix"); dimnames(m) <- list(feat$V2[keep_genes], as.character(bc))
message(sprintf("matrix: %d genes x %d cells (dropped %d control features)", nrow(m), ncol(m), sum(!keep_genes)))

cells <- fread(cells_gz)
cells[, cell_id := as.character(cell_id)]
cells <- cells[match(colnames(m), cell_id)]
stopifnot(!anyNA(cells$cell_id))
ok <- colSums(m) > 0 & !is.na(cells$x_centroid) & !is.na(cells$y_centroid)
m <- m[, ok]; cells <- cells[ok]
m <- m[rowSums(m) > 0, ]
message(sprintf("after filtering: %d genes x %d cells", nrow(m), ncol(m)))

meta <- data.table(cell_id = cells$cell_id, x = cells$x_centroid, y = cells$y_centroid, sample_id = "sample1",
                   total_counts = cells$transcript_counts, cell_area = cells$cell_area, nucleus_area = cells$nucleus_area)
writeMM(m, file.path(out, "counts.mtx"))
writeLines(rownames(m), file.path(out, "genes.tsv"))
writeLines(colnames(m), file.path(out, "cells.tsv"))
fwrite(meta, file.path(out, "cells.csv"))

write_yaml(list(
  name = "xenium_mouse_brain_10x", technology = "Xenium v1 (248-gene mouse brain panel)", species = "mouse",
  source = paste0(base_url, "_outs.zip (matrix + cells.csv downloaded separately)"),
  coordinate_units = "micron", samples = list(list(id = "sample1", path = "datasets/xenium_mouse_brain_10x/prepared/sample1")),
  neighbourhood = list(k = 15, radius_um = 50, note = "single-cell imaging; use kNN k=15 or 50 um radius"),
  genes = "all (targeted panel)", cell_type_column = NULL, reference_label_column = NULL
), file.path(root, "datasets", "xenium_mouse_brain_10x", "dataset.yaml"))
message("wrote ", out)
