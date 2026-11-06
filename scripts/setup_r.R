# Installs BANKSY (devel branch, cloned in vendor/Banksy) and its dependencies into the user R library.
#   Rscript scripts/setup_r.R
# Requires R >= 4.4 and, on Windows, Rtools (Rtools 4.5 for R 4.5/4.6: winget install --id RProject.Rtools)
# because the devel branch contains C++ code. Alternative without Rtools: BiocManager::install("Banksy")
# installs the Bioconductor release as a binary (older version, no lazy PCA).
options(repos = c(CRAN = "https://cloud.r-project.org"))
root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))

need <- function(p) p[!p %in% rownames(installed.packages())]
cran <- need(c("BiocManager", "remotes", "pkgbuild", "optparse", "yaml", "jsonlite", "data.table"))
if (length(cran)) install.packages(cran)

deps <- c("aricode", "BiocParallel", "dbscan", "Rcpp", "SpatialExperiment", "SingleCellExperiment",
          "SummarizedExperiment", "S4Vectors", "Matrix", "MatrixGenerics", "mclust", "igraph", "irlba",
          "leidenAlg", "uwot", "RcppHungarian", "GenomeInfoDb", "scuttle", "scater", "sessioninfo")
if (length(need(deps))) BiocManager::install(need(deps), update = FALSE, ask = FALSE)

if (!pkgbuild::has_build_tools(debug = FALSE))
  stop("Build tools (Rtools) not found: install Rtools, or use BiocManager::install('Banksy') for the release binary")
remotes::install_local(file.path(root, "vendor", "Banksy"), upgrade = "never", force = TRUE)
cat("Banksy", as.character(packageVersion("Banksy")), "installed\n")

# ---- BASS (vendor/BASS, Rcpp) + SPARK (GitHub, for geneSelect = "sparkx") + diceR (CytoCommunity Step3)
cran2 <- need(c("GIGrvg", "harmony", "label.switching", "mclust", "RcppDist", "RcppArmadillo", "diceR"))
if (length(cran2)) install.packages(cran2)
if (!requireNamespace("SPARK", quietly = TRUE)) remotes::install_github("xzhoulab/SPARK", upgrade = "never")
remotes::install_local(file.path(root, "vendor", "BASS"), upgrade = "never", force = TRUE)
cat("BASS", as.character(packageVersion("BASS")), "installed\n")

# ---- Seurat path for BANKSY (RunBanksy): SeuratWrappers from GitHub needs R.utils first
if (!requireNamespace("Seurat", quietly = TRUE)) install.packages("Seurat")
if (!requireNamespace("R.utils", quietly = TRUE)) install.packages("R.utils")
if (!requireNamespace("SeuratWrappers", quietly = TRUE)) remotes::install_github("satijalab/seurat-wrappers", upgrade = "never")
