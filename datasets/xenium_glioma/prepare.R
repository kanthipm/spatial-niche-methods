#!/usr/bin/env Rscript
# Lab Xenium 5K glioma SPLIT Seurat objects -> prepared/<sample>/ (see datasets/README.md). Run on the cluster.
# Keeps RCTD singlets only; cell type = first_type; coordinates = meta.data x / y.
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(data.table); library(yaml) })

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) normalizePath(args[1]) else normalizePath(".")   # repo root
samples <- c(
  sample1 = "/data/khasrawlab/amc259/xenium5000/GIANT/SPLIT/26-0029_R5F_DUKGNT-01_SPLIT_spatial.rds",
  sample2 = "/data/khasrawlab/amc259/xenium5000/GIANT/SPLIT/26-0052_RB5S_DUKGNT-02_SPLIT_spatial.rds",
  sample3 = "/data/khasrawlab/amc259/xenium5000/MOAB/SPLIT/23-0237_SPLIT_spatial.rds",
  sample4 = "/data/khasrawlab/amc259/xenium5000/MOAB/SPLIT/25-0211_SPLIT_spatial.rds"
)
assay <- "Xenium"; singlets_only <- TRUE

for (sid in names(samples)) {
  out <- file.path(root, "datasets", "xenium_glioma", "prepared", sid)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  seu <- readRDS(samples[[sid]])
  md <- seu@meta.data
  m <- GetAssayData(seu, assay = assay, layer = "counts")
  keep <- colSums(m) > 0 & !is.na(md$x) & !is.na(md$y)
  if (singlets_only && "spot_class" %in% names(md)) keep <- keep & md$spot_class == "singlet"
  m <- m[, keep]; md <- md[keep, ]
  m <- m[rowSums(m) > 0, ]
  ct <- if ("first_type" %in% names(md)) droplevels(factor(md$first_type)) else NA
  meta <- data.table(cell_id = colnames(m), x = md$x, y = md$y, sample_id = sid, cell_type = as.character(ct),
                     total_counts = md[[paste0("nCount_", assay)]], n_genes = md[[paste0("nFeature_", assay)]])
  if ("spot_class" %in% names(md)) meta[, spot_class := md$spot_class]
  if ("second_type" %in% names(md)) meta[, second_type := as.character(md$second_type)]
  writeMM(m, file.path(out, "counts.mtx"))
  writeLines(rownames(m), file.path(out, "genes.tsv"))
  writeLines(colnames(m), file.path(out, "cells.tsv"))
  fwrite(meta, file.path(out, "cells.csv"))
  message(sprintf("%s: %d genes x %d cells (of %d) -> %s", sid, nrow(m), ncol(m), ncol(seu), out))
}

write_yaml(list(
  name = "xenium_glioma", technology = "Xenium Prime 5K", species = "human", source = "lab (khasrawlab) SPLIT Seurat objects",
  coordinate_units = "micron (assumed; check seu@meta.data x/y)",
  samples = lapply(names(samples), function(s) list(id = s, path = file.path("datasets/xenium_glioma/prepared", s))),
  neighbourhood = list(k = 15, radius_um = 50, note = "single-cell imaging; use kNN k=15 or 50 um radius"),
  genes = "all (5K panel)", cell_type_column = "cell_type", cell_type_source = "RCTD first_type, singlets only",
  reference_label_column = NULL, programs = "benchmark/programs/glioma.yaml"
), file.path(root, "datasets", "xenium_glioma", "dataset.yaml"))
