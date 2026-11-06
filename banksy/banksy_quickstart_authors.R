# Authors' "Quick start" from vendor/Banksy/README.md (devel @ 77dcbf4), copied verbatim.
# Only the lines marked "# ADDED" are not from the README: they save the plots to files
# because Rscript has no screen device.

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

# QC based on total counts
qcstats <- perCellQCMetrics(se)
thres <- quantile(qcstats$total, c(0.05, 0.98))
keep <- (qcstats$total > thres[1]) & (qcstats$total < thres[2])
se <- se[, keep]

# Normalization to mean library size
se <- computeLibraryFactors(se)
aname <- "normcounts"
assay(se, aname) <- normalizeCounts(se, log = FALSE)

lambda <- c(0, 0.2)

se <- Banksy::runBanksyPCA(se, assay_name = aname, lambda = lambda, k_geom = 15)

set.seed(1000)
se <- Banksy::runBanksyUMAP(se, use_agf = FALSE, lambda = lambda)
se <- Banksy::clusterBanksy(se, use_agf = FALSE, lambda = lambda, resolution = 1.2)

se <- Banksy::connectClusters(se)

cnames <- colnames(colData(se))
cnames <- cnames[grep("^clust", cnames)]
colData(se) <- cbind(colData(se), spatialCoords(se))

plot_nsp <- plotColData(se,
    x = "sdimx", y = "sdimy",
    point_size = 0.6, colour_by = cnames[1]
)
plot_bank <- plotColData(se,
    x = "sdimx", y = "sdimy",
    point_size = 0.6, colour_by = cnames[2]
)

plot_grid(plot_nsp + coord_equal(), plot_bank + coord_equal(), ncol = 2)

plot_grid(
    plot_nsp + facet_wrap(~colour_by),
    plot_bank + facet_wrap(~colour_by),
    ncol = 2
)

rdnames <- reducedDimNames(se)

umap_nsp <- plotReducedDim(se,
    dimred = grep("UMAP.*lam0$", rdnames, value = TRUE),
    colour_by = cnames[1]
)
umap_bank <- plotReducedDim(se,
    dimred = grep("UMAP.*lam0.2$", rdnames, value = TRUE),
    colour_by = cnames[2]
)
plot_grid(
    umap_nsp,
    umap_bank,
    ncol = 2
)

# ADDED: save the three figures and the cluster table (Rscript cannot display plots)
out <- "outputs/banksy/quickstart_authors"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(out, "spatial_clusters.png"), plot_grid(plot_nsp + coord_equal(), plot_bank + coord_equal(), ncol = 2), width = 12, height = 6, dpi = 120)
ggsave(file.path(out, "spatial_clusters_faceted.png"), plot_grid(plot_nsp + facet_wrap(~colour_by), plot_bank + facet_wrap(~colour_by), ncol = 2), width = 16, height = 8, dpi = 120)
ggsave(file.path(out, "umap.png"), plot_grid(umap_nsp, umap_bank, ncol = 2), width = 12, height = 6, dpi = 120)
write.csv(as.data.frame(colData(se)[, c(cnames, "sdimx", "sdimy")]), file.path(out, "clusters.csv"))
print(table(colData(se)[[cnames[1]]], colData(se)[[cnames[2]]]))
