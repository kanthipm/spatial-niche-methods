#!/usr/bin/env Rscript
# Run BASS (zhengli09/BASS, official R package) from a YAML config.
# Workflow = the authors' vignette (https://zhengli09.github.io/BASS-Analysis/):
#   createBASSObject(X, xy, C, R, ...) -> BASS.preprocess -> BASS.run -> BASS.postprocess -> BASS@results$c / $z
# X = list of genes x cells count matrices (one per sample), xy = list of cells x 2 coordinate matrices.
suppressPackageStartupMessages({
  library(optparse); library(yaml); library(jsonlite); library(data.table); library(Matrix); library(BASS)
})
opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character"), make_option("--run_id", type = "character", default = NULL))))
if (is.null(opt$config)) stop("--config is required")
cfg <- yaml::read_yaml(opt$config)
if (!is.null(opt$run_id)) cfg$run_id <- opt$run_id
repo_root <- normalizePath(file.path(dirname(normalizePath(opt$config)), ".."))
resolve <- function(p) if (grepl("^([A-Za-z]:|/)", p)) p else file.path(repo_root, p)
out_dir <- file.path(resolve(cfg$output_dir), cfg$run_id)
native <- file.path(out_dir, "native_results")
dir.create(native, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()
msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")
seed <- if (is.null(cfg$seed)) 0 else cfg$seed
set.seed(seed)

# ---------------------------------------------------------------- input (prepared sample folders) -----
inp <- cfg$input
if (inp$type != "prepared") stop("run_bass.R supports input.type: prepared (datasets/README.md)")
dirs <- resolve(unlist(if (!is.null(inp$paths)) inp$paths else inp$path))
parts <- lapply(dirs, function(d) {
  m <- as(readMM(file.path(d, "counts.mtx")), "CsparseMatrix")
  dimnames(m) <- list(readLines(file.path(d, "genes.tsv")), readLines(file.path(d, "cells.tsv")))
  md <- as.data.frame(fread(file.path(d, "cells.csv"))); rownames(md) <- as.character(md$cell_id)
  if (!is.null(inp$subsample_n_obs) && ncol(m) > inp$subsample_n_obs) {
    keep <- sort(sample(ncol(m), inp$subsample_n_obs)); m <- m[, keep]; md <- md[keep, ]
    msg("subsampled %s to %d cells", basename(d), ncol(m))
  }
  list(m = m, md = md)
})
genes <- Reduce(intersect, lapply(parts, function(p) rownames(p$m)))
X <- lapply(parts, function(p) as.matrix(p$m[genes, , drop = FALSE]))      # BASS wants dense P x N matrices
xy <- lapply(parts, function(p) { l <- as.matrix(p$md[, c("x", "y")]); rownames(l) <- rownames(p$md); l })
md_all <- do.call(rbind, lapply(parts, function(p) p$md))
msg("input: %d sample(s), %d genes, %s cells", length(X), length(genes), paste(sapply(X, ncol), collapse = "+"))

# ---------------------------------------------------------------- BASS -----
b <- cfg$bass
msg("createBASSObject(C=%d cell types, R=%d domains, init=%s, beta_method=%s, burnin=%d, nsample=%d)",
    b$C, b$R, b$init_method, b$beta_method, b$burnin, b$nsample)
BASS <- createBASSObject(X, xy, C = b$C, R = b$R, init_method = b$init_method, beta_method = b$beta_method,
                         beta = b$beta, k = b$k, burnin = b$burnin, nsample = b$nsample)
pp <- cfg$preprocess
nHVG <- min(pp$nHVG, length(genes)); nSE <- min(pp$nSE, length(genes))
BASS <- BASS.preprocess(BASS, doLogNormalize = isTRUE(pp$doLogNormalize), geneSelect = pp$geneSelect,
                        doPCA = isTRUE(pp$doPCA), scaleFeature = isTRUE(pp$scaleFeature),
                        doBatchCorrect = isTRUE(pp$doBatchCorrect) && length(X) > 1,
                        nHVG = nHVG, nSE = nSE, nPC = min(pp$nPC, nHVG - 1))
BASS <- BASS.run(BASS)
BASS <- BASS.postprocess(BASS)
clabels <- unlist(BASS@results$c)   # cell types, per sample list
zlabels <- unlist(BASS@results$z)   # spatial domains
ids <- unlist(lapply(xy, rownames))
stopifnot(length(zlabels) == length(ids))

# ---------------------------------------------------------------- outputs -----
fwrite(data.frame(cell_id = ids, label = zlabels), file.path(out_dir, "labels.csv"))        # domains = contract label
fwrite(data.frame(cell_id = ids, cell_type = clabels, domain = zlabels), file.path(native, "bass_labels.csv"))
fwrite(data.frame(cell_id = ids, x = unlist(lapply(xy, function(l) l[, 1])), y = unlist(lapply(xy, function(l) l[, 2]))),
       file.path(out_dir, "coordinates.csv"))
fwrite(as.data.frame(table(cell_type = clabels, domain = zlabels)), file.path(native, "celltype_by_domain_counts.csv"))
if (!is.null(BASS@results$pi)) write.csv(BASS@results$pi, file.path(native, "domain_celltype_composition_pi.csv"))
if (isTRUE(cfg$save_rds)) saveRDS(BASS, file.path(out_dir, "bass_object.rds"))
ct_col <- inp$cell_type_key
if (!is.null(ct_col) && ct_col %in% names(md_all))
  fwrite(as.data.frame(table(domain = zlabels, cell_type = md_all[ids, ct_col])), file.path(native, "domain_composition_counts.csv"))
meta <- list(method = "BASS", package_version = as.character(packageVersion("BASS")), r_version = R.version.string,
             run_id = cfg$run_id, config = cfg, n_cells = length(ids), n_genes = length(genes), n_samples = length(X),
             label_column = "domain", embedding = NULL, n_clusters = length(unique(zlabels)),
             n_cell_types_found = length(unique(clabels)), beta = BASS@results$beta,
             runtime_sec = as.numeric(difftime(Sys.time(), t0, units = "secs")),
             timestamp = format(t0, "%Y-%m-%dT%H:%M:%S%z"), status = "success")
write_json(meta, file.path(out_dir, "run_metadata.json"), auto_unbox = TRUE, pretty = TRUE, null = "null")
msg("Done in %.1f s: %d domains, %d cell types. Outputs in %s", meta$runtime_sec, meta$n_clusters, meta$n_cell_types_found, out_dir)
