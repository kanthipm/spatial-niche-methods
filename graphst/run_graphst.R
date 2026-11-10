#!/usr/bin/env Rscript
# R entry point for GraphST: launches graphst/run_graphst.py inside envs/graphst.
#   Rscript graphst/run_graphst.R --config config/graphst_xenium_mouse_brain.yaml
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(this_file), "..", "common", "run_python_method.R"))
run_python_method("graphst", "run_graphst.py")
