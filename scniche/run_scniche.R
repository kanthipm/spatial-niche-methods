#!/usr/bin/env Rscript
# R entry point for scNiche: launches scniche/run_scniche.py inside envs/scniche.
#   Rscript scniche/run_scniche.R --config config/scniche_xenium_mouse_brain.yaml
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(this_file), "..", "common", "run_python_method.R"))
run_python_method("scniche", "run_scniche.py")
