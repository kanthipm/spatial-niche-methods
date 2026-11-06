#!/usr/bin/env Rscript
# R entry point for STAGATE: launches stagate/run_stagate.py inside envs/stagate.
#   Rscript stagate/run_stagate.R --config config/stagate_xenium_mouse_brain.yaml
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(this_file), "..", "common", "run_python_method.R"))
run_python_method("stagate", "run_stagate.py")
