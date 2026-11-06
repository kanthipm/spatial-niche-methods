#!/usr/bin/env Rscript
# R entry point for CytoCommunity: launches cytocommunity/run_cytocommunity.py inside envs/cytocommunity.
#   Rscript cytocommunity/run_cytocommunity.R --config config/cytocommunity_xenium_mouse_brain.yaml
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(this_file), "..", "common", "run_python_method.R"))
run_python_method("cytocommunity", "run_cytocommunity.py")
