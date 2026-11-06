# Domain segmentation: the "Running BANKSY" block of vendor/Banksy/vignettes/domain-segment.Rmd, verbatim,
# applied to the bundled hippocampus data (the vignette's STARmap matrix needs a Single Cell Portal login).
# Data loading / QC / normalisation lines are the README quick start. Lines marked "# ADDED" save outputs.

library(Banksy)
library(SummarizedExperiment)
library(SpatialExperiment)
library(scuttle)
library(scater)
library(cowplot)
library(ggplot2)

data(hippocampus)
gcm <- hippocampus$expression
locs <- as.matrix(hippocampus$locations)

se <- SpatialExperiment(assay = list(counts = gcm), spatialCoords = locs)
qcstats <- perCellQCMetrics(se)
thres <- quantile(qcstats$total, c(0.05, 0.98))
keep <- (qcstats$total > thres[1]) & (qcstats$total < thres[2])
se <- se[, keep]
se <- computeLibraryFactors(se)
aname <- "normcounts"
assay(se, aname) <- normalizeCounts(se, log = FALSE)

# ---- vignette "Running BANKSY" block (assay_name added because this object also holds raw counts)
lambda <- 0.8
k_geom <- 30
npcs <- 50

set.seed(1000)
se <- Banksy::runBanksyPCA(se, assay_name = aname, lambda = lambda, npcs = npcs, k_geom = k_geom)

set.seed(1000)
se <- Banksy::clusterBanksy(se, lambda = lambda, npcs = npcs, resolution = 0.6)

head(colData(se))

cnames <- colnames(colData(se))
cnames <- cnames[grep("^clust", cnames)]

# vignette plots with x = "X", y = "Y"; hippocampus coordinates are named sdimx / sdimy
colData(se) <- cbind(colData(se), spatialCoords(se))
p <- plotColData(se, x = "sdimx", y = "sdimy", point_size = 0.6, colour_by = cnames[1]) +
    coord_equal()

# ADDED
out <- "outputs/banksy/domain_authors"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(out, "domains.png"), p, width = 8, height = 7, dpi = 120)
write.csv(as.data.frame(colData(se)[, c(cnames, "sdimx", "sdimy")]), file.path(out, "domains.csv"))
print(table(colData(se)[[cnames[1]]]))
