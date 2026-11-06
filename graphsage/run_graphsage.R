#!/usr/bin/env Rscript
# R entry point for the GraphSAGE baseline. Uses envs/graphsage if present, otherwise envs/stagate (same stack).
#   Rscript graphsage/run_graphsage.R --config config/graphsage_xenium_mouse_brain.yaml
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- normalizePath(file.path(dirname(this_file), ".."))
if (Sys.getenv("GRAPHSAGE_PYTHON") == "" && !dir.exists(file.path(root, "envs", "graphsage"))) {
  cand <- file.path(root, "envs", "stagate", c("Scripts/python.exe", "bin/python"))
  cand <- cand[file.exists(cand)]
  if (length(cand)) Sys.setenv(GRAPHSAGE_PYTHON = cand[1])
}
source(file.path(root, "common", "run_python_method.R"))
run_python_method("graphsage", "run_graphsage.py")
