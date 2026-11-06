# Seurat-style BANKSY run on the package's hippocampus data, following
# https://github.com/satijalab/seurat-wrappers/blob/master/docs/banksy.md
# ("locations provided explicitly" + "scaling to large datasets" sections).
# Same shape as the Xenium script: swap the CreateSeuratObject block for readRDS(<your .rds>).

library(Seurat)
library(SeuratWrappers)
library(Banksy)

#load: counts matrix + x/y per cell (your data: sample1 <- readRDS(...))
data(hippocampus)
sample1 <- CreateSeuratObject(counts = hippocampus$expression, meta.data = hippocampus$locations)
sample1   # 120 genes x 10944 cells; coordinates in meta.data columns sdimx / sdimy

#qc + normalise
sample1 <- subset(sample1,
                  nCount_RNA > quantile(sample1$nCount_RNA, 0.05) &
                  nCount_RNA < quantile(sample1$nCount_RNA, 0.98))
sample1 <- NormalizeData(sample1)
sample1 <- FindVariableFeatures(sample1)

#banksy, domain mode (lazy = TRUE: embedding stored as reduction "BANKSY", no RunPCA needed)
sample1 <- RunBanksy(sample1, lazy = TRUE, npcs = 50,
                     lambda = 0.8, k_geom = 30, use_agf = FALSE,
                     dimx = 'sdimx', dimy = 'sdimy',
                     assay = 'RNA', slot = 'data', features = 'all',
                     assay_name = 'BANKSY', verbose = TRUE)

# ---- cluster
sample1 <- FindNeighbors(sample1, reduction = 'BANKSY', dims = 1:50)
sample1 <- FindClusters(sample1, resolution = 0.5)
sample1
print(table(sample1$seurat_clusters))

# ---- outputs
out_dir <- "outputs/banksy/seurat_example"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
res <- data.frame(cell_id = colnames(sample1), domain = sample1$seurat_clusters,
                  sample1@meta.data[, c("sdimx", "sdimy")])
write.csv(res, file.path(out_dir, "banksy_domains.csv"), row.names = FALSE)
png(file.path(out_dir, "banksy_domains.png"), width = 1600, height = 1400, res = 150)
print(FeatureScatter(sample1, 'sdimx', 'sdimy', pt.size = 0.75) + ggplot2::coord_equal())
dev.off()
saveRDS(sample1, file.path(out_dir, "seurat_object.rds"))

