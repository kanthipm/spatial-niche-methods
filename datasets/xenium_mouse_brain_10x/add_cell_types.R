#!/usr/bin/env Rscript
# Adds a cell_type column to prepared/sample1/cells.csv from a BANKSY cell-typing run (lambda 0.2), because the
# 10x subset ships no cell-type labels and scNiche / CytoCommunity need one. TEST USE ONLY: these are clusters,
# not curated cell types.  Run after:  Rscript banksy/run_banksy.R --config config/banksy_xenium_mouse_brain_celltypes.yaml
suppressPackageStartupMessages({ library(data.table); library(yaml) })
args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
root <- if (length(args)) normalizePath(args[1]) else normalizePath(file.path(dirname(script), "..", ".."))
prep <- file.path(root, "datasets", "xenium_mouse_brain_10x", "prepared", "sample1")
lab <- fread(file.path(root, "outputs", "banksy", "xenium_mouse_brain_celltypes", "labels.csv"), colClasses = c(cell_id = "character"))
cells <- fread(file.path(prep, "cells.csv"), colClasses = c(cell_id = "character"))
cells[, cell_type := paste0("banksy_ct", lab$label[match(cell_id, lab$cell_id)])]
stopifnot(!anyNA(lab$label[match(cells$cell_id, lab$cell_id)]))
fwrite(cells, file.path(prep, "cells.csv"))
y <- read_yaml(file.path(root, "datasets", "xenium_mouse_brain_10x", "dataset.yaml"))
y$cell_type_column <- "cell_type"; y$cell_type_source <- "BANKSY lambda=0.2 leiden clusters (pseudo cell types, test use only)"
write_yaml(y, file.path(root, "datasets", "xenium_mouse_brain_10x", "dataset.yaml"))
cat("cell_type column added:", length(unique(cells$cell_type)), "types\n")
