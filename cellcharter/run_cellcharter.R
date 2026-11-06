#!/usr/bin/env Rscript
# R entry point for CellCharter: launches cellcharter/run_cellcharter.py inside envs/cellcharter.
#   Rscript cellcharter/run_cellcharter.R --config config/cellcharter_xenium_mouse_brain.yaml
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(this_file), "..", "common", "run_python_method.R"))
run_python_method("cellcharter", "run_cellcharter.py")
