# BANKSY domain segmentation on one Xenium sample stored as a Seurat object (cluster workflow).
# Needs R >= 4.4 (OnDemand image ondemand_bioconductor-4.4.2.sif), Seurat, and:
#   remotes::install_github("prabhakarlab/Banksy"); remotes::install_github("satijalab/seurat-wrappers")
# Follows https://github.com/satijalab/seurat-wrappers/blob/master/docs/banksy.md ("Scaling to large datasets").
# Tested locally on the package hippocampus data via banksy/run_banksy_seurat_example.R.

library(Seurat)
library(SeuratWrappers)
library(Banksy)

in_file <- "/data/khasrawlab/amc259/xenium5000/GIANT/SPLIT/26-0029_R5F_DUKGNT-01_SPLIT_spatial.rds"
out_dir <- "/data/khasrawlab/kpm42/banksy/sample1"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sample1 <- readRDS(in_file)   # assay "Xenium", raw counts, coordinates in meta.data x / y, RCTD labels in first_type

# qc + normalise
sample1 <- subset(sample1,
                  nCount_Xenium > quantile(sample1$nCount_Xenium, 0.05) &
                  nCount_Xenium < quantile(sample1$nCount_Xenium, 0.98))
sample1 <- NormalizeData(sample1)
sample1 <- FindVariableFeatures(sample1)

# banksy, domain mode
sample1 <- RunBanksy(sample1, lazy = TRUE, npcs = 50,
                     lambda = 0.8, k_geom = 30, use_agf = FALSE,
                     dimx = 'x', dimy = 'y',
                     assay = 'Xenium', slot = 'data', features = 'variable',
                     assay_name = 'BANKSY', verbose = TRUE)

# cluster
sample1 <- FindNeighbors(sample1, reduction = 'BANKSY', dims = 1:50)
sample1 <- FindClusters(sample1, resolution = 0.5)
print(table(sample1$seurat_clusters))
print(table(sample1$seurat_clusters, sample1$first_type))

# outputs
res <- data.frame(cell_id = colnames(sample1), domain = sample1$seurat_clusters,
                  sample1@meta.data[, c("x", "y", "first_type")])
write.csv(res, file.path(out_dir, "banksy_domains.csv"), row.names = FALSE)
png(file.path(out_dir, "banksy_domains.png"), width = 1600, height = 1400, res = 150)
print(FeatureScatter(sample1, 'x', 'y', pt.size = 0.5) + ggplot2::coord_equal())
dev.off()
saveRDS(sample1, file.path(out_dir, "seurat_banksy.rds"))
