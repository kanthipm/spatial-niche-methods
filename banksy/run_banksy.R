#!/usr/bin/env Rscript
# Run BANKSY (official R package, prabhakarlab/Banksy) from a YAML config.
# Workflow follows the package README and the domain-segment / multi-sample vignettes.

suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(jsonlite)
  library(data.table)
  library(Matrix)
  library(SummarizedExperiment)
  library(SpatialExperiment)
  library(Banksy)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", help = "Path to YAML config"),
  make_option("--run_id", type = "character", default = NULL, help = "Override run_id from config")
)))
if (is.null(opt$config)) stop("--config is required")

# YAML 1.1 treats bare y/n as booleans; keep them as strings so column names like "y" survive
yaml_handlers <- list("bool#yes" = function(x) if (tolower(x) %in% c("y")) x else TRUE,
                      "bool#no" = function(x) if (tolower(x) %in% c("n")) x else FALSE)
cfg <- yaml::read_yaml(opt$config, handlers = yaml_handlers)
if (!is.null(opt$run_id)) cfg$run_id <- opt$run_id
repo_root <- normalizePath(file.path(dirname(normalizePath(opt$config)), ".."), mustWork = FALSE)
resolve <- function(p) if (is.null(p) || grepl("^([A-Za-z]:|/)", p)) p else file.path(repo_root, p)

out_dir <- file.path(resolve(cfg$output_dir), cfg$run_id)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()
msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")

# ---------------------------------------------------------------- input -----
read_coords <- function(path, id_col, x_col, y_col, z_col = NULL) {
  df <- fread(path)
  for (c in c(id_col, x_col, y_col, z_col)) if (!c %in% names(df)) stop("coordinates file missing column: ", c)
  locs <- as.matrix(df[, c(x_col, y_col, z_col), with = FALSE])
  rownames(locs) <- as.character(df[[id_col]])
  storage.mode(locs) <- "double"
  colnames(locs) <- c("sdimx", "sdimy", if (!is.null(z_col)) "sdimz")
  locs
}

read_expression <- function(inp) {
  if (inp$type == "csv") {
    df <- fread(inp$expression)
    genes <- as.character(df[[1]])
    m <- as.matrix(df[, -1])
    rownames(m) <- genes
    m <- Matrix(m, sparse = TRUE)
  } else if (inp$type == "mtx") {
    m <- readMM(inp$expression)
    genes <- fread(inp$features, header = FALSE)[[1]]
    cells <- fread(inp$barcodes, header = FALSE)[[1]]
    if (nrow(m) != length(genes) || ncol(m) != length(cells))
      stop("mtx dims (", nrow(m), "x", ncol(m), ") do not match features/barcodes lengths")
    dimnames(m) <- list(genes, cells)
    m <- as(m, "CsparseMatrix")
  } else stop("unknown input type: ", inp$type)
  m
}

build_spe <- function(cfg) {
  inp <- cfg$input
  if (inp$type == "builtin_hippocampus") {
    data(hippocampus, package = "Banksy")
    gcm <- hippocampus$expression
    locs <- as.matrix(hippocampus$locations)
    colnames(locs) <- c("sdimx", "sdimy")
    msg("Using bundled Banksy::hippocampus (VeraFISH, %d genes x %d cells)", nrow(gcm), ncol(gcm))
    return(SpatialExperiment(assay = list(counts = gcm), spatialCoords = locs))
  }
  if (inp$type == "builtin_rings") {
    data(rings, package = "Banksy")
    msg("Using bundled Banksy::rings (simulated)")
    return(rings)
  }
  if (inp$type == "rds") {
    se <- readRDS(resolve(inp$path))
    if (!inherits(se, "SpatialExperiment")) stop("RDS must contain a SpatialExperiment")
    return(se)
  }
  if (inp$type == "prepared") {   # datasets/README.md format; one folder or a list of folders (one per sample)
    dirs <- resolve(unlist(if (!is.null(inp$paths)) inp$paths else inp$path))
    parts <- lapply(dirs, function(d) {
      for (f in c("counts.mtx", "genes.tsv", "cells.tsv", "cells.csv")) if (!file.exists(file.path(d, f))) stop("prepared sample folder missing ", f, ": ", d)
      m <- as(readMM(file.path(d, "counts.mtx")), "CsparseMatrix")
      dimnames(m) <- list(readLines(file.path(d, "genes.tsv")), readLines(file.path(d, "cells.tsv")))
      md <- as.data.frame(fread(file.path(d, "cells.csv"))); rownames(md) <- as.character(md$cell_id)
      if (!identical(rownames(md), colnames(m))) stop("cells.csv order does not match cells.tsv in ", d)
      list(m = m, md = md)
    })
    genes <- Reduce(intersect, lapply(parts, function(p) rownames(p$m)))
    gcm <- do.call(cbind, lapply(parts, function(p) p$m[genes, , drop = FALSE]))
    md <- do.call(rbind, lapply(parts, function(p) p$md))
    if (anyDuplicated(colnames(gcm))) stop("duplicated cell ids across prepared samples")
    locs <- as.matrix(md[, c("x", "y")]); colnames(locs) <- c("sdimx", "sdimy"); storage.mode(locs) <- "double"
    msg("prepared input: %d sample(s), %d genes x %d cells", length(dirs), nrow(gcm), ncol(gcm))
    return(SpatialExperiment(assay = list(counts = gcm), spatialCoords = locs,
                             colData = DataFrame(md[, setdiff(names(md), c("cell_id", "x", "y")), drop = FALSE])))
  }
  inp$expression <- resolve(inp$expression); inp$coordinates <- resolve(inp$coordinates)
  if (!is.null(inp$features)) inp$features <- resolve(inp$features)
  if (!is.null(inp$barcodes)) inp$barcodes <- resolve(inp$barcodes)
  for (f in c(inp$expression, inp$coordinates, inp$features, inp$barcodes))
    if (!file.exists(f)) stop("input file not found: ", f)
  gcm <- read_expression(inp)
  cc <- inp$coordinate_columns
  locs <- read_coords(inp$coordinates, cc$id, cc$x, cc$y, cc$z)
  if (anyDuplicated(colnames(gcm))) stop("duplicated cell ids in expression matrix")
  if (anyDuplicated(rownames(locs))) stop("duplicated cell ids in coordinates")
  common <- intersect(colnames(gcm), rownames(locs))
  if (length(common) == 0) stop("no overlapping cell ids between expression columns and coordinate ids")
  if (length(common) < ncol(gcm) || length(common) < nrow(locs))
    msg("WARNING: keeping %d cells common to expression (%d) and coordinates (%d)", length(common), ncol(gcm), nrow(locs))
  gcm <- gcm[, common, drop = FALSE]; locs <- locs[common, , drop = FALSE]
  if (any(is.na(locs))) stop("NA values in coordinates")
  cd <- NULL
  if (!is.null(inp$metadata)) {
    md <- fread(resolve(inp$metadata))
    if (!cc$id %in% names(md)) stop("metadata file missing id column: ", cc$id)
    md <- as.data.frame(md); rownames(md) <- as.character(md[[cc$id]])
    missing <- setdiff(common, rownames(md))
    if (length(missing)) stop(length(missing), " cells have no metadata row (e.g. ", missing[1], ")")
    cd <- DataFrame(md[common, setdiff(names(md), cc$id), drop = FALSE])
  }
  SpatialExperiment(assay = list(counts = gcm), spatialCoords = locs, colData = cd)
}

se <- build_spe(cfg)
if (is.null(colnames(se))) colnames(se) <- paste0("cell_", seq_len(ncol(se)))
msg("SpatialExperiment: %d genes x %d cells", nrow(se), ncol(se))

group <- cfg$banksy$group
if (!is.null(group) && !group %in% colnames(colData(se))) stop("group column not in colData: ", group)

# ----------------------------------------------------------- QC + norm ------
aname <- cfg$assay_name
if (is.null(aname)) aname <- "counts"
if (isTRUE(cfg$qc$enabled)) {
  suppressPackageStartupMessages(library(scuttle))
  qcstats <- perCellQCMetrics(se, assay.type = "counts")
  q <- cfg$qc$total_counts_quantiles
  thres <- quantile(qcstats$total, q)
  keep <- (qcstats$total > thres[1]) & (qcstats$total < thres[2])
  msg("QC: keeping %d / %d cells (total counts within quantiles %s)", sum(keep), ncol(se), paste(q, collapse = "-"))
  se <- se[, keep]
}
if (isTRUE(cfg$normalize)) {
  suppressPackageStartupMessages(library(scuttle))
  se <- computeLibraryFactors(se, assay.type = "counts")
  aname <- "normcounts"
  assay(se, aname) <- normalizeCounts(se, assay.type = "counts", log = FALSE)
  msg("Normalized to mean library size -> assay '%s'", aname)
}
if (!aname %in% assayNames(se)) stop("assay '", aname, "' not found; available: ", paste(assayNames(se), collapse = ", "))

# ---------------------------------------------------------------- BANKSY ----
b <- cfg$banksy
lambda <- as.numeric(b$lambda)
msg("runBanksyPCA: mode=%s lambda=%s k_geom=%d npcs=%d use_agf=%s lazy=%s",
    b$mode, paste(lambda, collapse = ","), b$k_geom, b$npcs, b$use_agf, b$lazy)
set.seed(b$seed)
se <- runBanksyPCA(se, use_agf = b$use_agf, lambda = lambda, npcs = b$npcs, assay_name = aname,
                   k_geom = b$k_geom, spatial_mode = b$spatial_mode, group = group,
                   seed = b$seed, lazy = b$lazy)
if (isTRUE(cfg$umap)) {
  set.seed(b$seed)
  se <- runBanksyUMAP(se, use_agf = b$use_agf, lambda = lambda, npcs = b$npcs, group = group, seed = b$seed)
}
cl <- cfg$clustering
if (!is.null(cl$target_n_clusters)) {   # equal-resolution rule: bisection on the Leiden resolution
  target <- as.integer(cl$target_n_clusters)
  n_at <- function(r) { set.seed(b$seed); s <- clusterBanksy(se, use_agf = b$use_agf, lambda = lambda[1], npcs = b$npcs, algo = cl$algo,
                        k_neighbors = cl$k_neighbors, resolution = r, seed = b$seed); length(unique(colData(s)[[tail(clusterNames(s), 1)]])) }
  lo <- 0.02; hi <- 5; tried <- c()
  tried[as.character(lo)] <- n_at(lo); tried[as.character(hi)] <- n_at(hi)
  if (tried[as.character(lo)] < target && tried[as.character(hi)] > target) for (i in 1:20) {
    mid <- sqrt(lo * hi); n <- n_at(mid); tried[as.character(mid)] <- n
    if (n == target) break
    if (n < target) lo <- mid else hi <- mid
  }
  best <- as.numeric(names(tried))[which.min(abs(tried - target))]
  msg("resolution search: target %d -> resolution %.4f (%d clusters)", target, best, tried[which.min(abs(tried - target))])
  cl$resolution <- best
}
set.seed(b$seed)
se <- clusterBanksy(se, use_agf = b$use_agf, lambda = lambda, npcs = b$npcs, algo = cl$algo,
                    k_neighbors = cl$k_neighbors, resolution = as.numeric(cl$resolution), seed = b$seed)
cnames <- clusterNames(se)
if (length(cnames) > 1 && isTRUE(cl$connect_clusters)) se <- connectClusters(se)
if (isTRUE(cl$smooth_labels)) {
  if (is.null(group)) se <- smoothLabels(se, k = cl$smooth_k) else {
    parts <- lapply(split(seq_len(ncol(se)), colData(se)[[group]]), function(i) smoothLabels(se[, i], k = cl$smooth_k, verbose = FALSE))
    se <- do.call(cbind, parts)
  }
}
cnames <- clusterNames(se)
msg("Cluster columns: %s", paste(cnames, collapse = ", "))

# ---------------------------------------------------------------- outputs ---
ids <- colnames(se)
cl_df <- data.frame(cell_id = ids, as.data.frame(colData(se)[, cnames, drop = FALSE]), check.names = FALSE)
for (nm in cnames) cl_df[[paste0(nm, "_n")]] <- NULL
fwrite(cl_df, file.path(out_dir, "clusters.csv"))
# output contract (datasets/README.md / docs/BENCHMARK_DESIGN.md): labels.csv = final label per cell, embedding.csv
label_col <- if (any(grepl("_smooth$", cnames))) tail(grep("_smooth$", cnames, value = TRUE), 1) else tail(cnames, 1)
fwrite(data.frame(cell_id = ids, label = colData(se)[[label_col]]), file.path(out_dir, "labels.csv"))
emb_name <- grep("^PCA_", reducedDimNames(se), value = TRUE)[1]
if (!is.na(emb_name)) fwrite(data.frame(cell_id = ids, reducedDim(se, emb_name), check.names = FALSE), file.path(out_dir, "embedding.csv"))
for (rd in reducedDimNames(se)) {
  m <- reducedDim(se, rd)
  fwrite(data.frame(cell_id = ids, m, check.names = FALSE), file.path(out_dir, paste0("embedding_", rd, ".csv")))
}
fwrite(data.frame(cell_id = ids, spatialCoords(se), check.names = FALSE), file.path(out_dir, "coordinates.csv"))
if (isTRUE(cfg$save_rds)) saveRDS(se, file.path(out_dir, "spe.rds"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
meta <- list(
  method = "BANKSY", package = "Banksy", package_version = as.character(packageVersion("Banksy")),
  r_version = R.version.string, run_id = cfg$run_id, config_file = normalizePath(opt$config),
  config = cfg, n_cells = ncol(se), n_genes = nrow(se), assay_used = aname,
  cluster_columns = cnames, label_column = label_col, embedding = emb_name, n_clusters = lapply(setNames(cnames, cnames), function(n) length(unique(colData(se)[[n]]))),
  reduced_dims = reducedDimNames(se), runtime_sec = as.numeric(difftime(Sys.time(), t0, units = "secs")),
  timestamp = format(t0, "%Y-%m-%dT%H:%M:%S%z"), status = "success")
write_json(meta, file.path(out_dir, "run_metadata.json"), auto_unbox = TRUE, pretty = TRUE, null = "null")
msg("Done in %.1f s. Outputs in %s", meta$runtime_sec, out_dir)
