# Writes the Banksy hippocampus example in the CSV layout the runners accept, so you can see the
# expected input format and test the CSV code path:
#   Rscript scripts/make_example_csv.R   -> data/example_csv/{counts.csv, coordinates.csv, metadata.csv}
suppressPackageStartupMessages({ library(Banksy); library(data.table) })
root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
out <- file.path(root, "data", "example_csv"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
data(hippocampus, package = "Banksy")
gcm <- hippocampus$expression                      # genes x cells, integer counts
ids <- paste0("cell_", seq_len(ncol(gcm)))
colnames(gcm) <- ids
fwrite(data.table(gene = rownames(gcm), as.data.table(as.matrix(gcm))), file.path(out, "counts.csv"))
locs <- hippocampus$locations
fwrite(data.table(cell_id = ids, x = locs[, 1], y = locs[, 2]), file.path(out, "coordinates.csv"))
fwrite(data.table(cell_id = ids, sample_id = "hippocampus_1"), file.path(out, "metadata.csv"))
cat("wrote", out, ":", nrow(gcm), "genes x", ncol(gcm), "cells\n")
