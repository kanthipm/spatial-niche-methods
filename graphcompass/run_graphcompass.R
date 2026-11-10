#!/usr/bin/env Rscript
# R entry point for GraphCompass: launches graphcompass/run_graphcompass.py inside envs/graphcompass.
#   Rscript graphcompass/run_graphcompass.R --config config/graphcompass_example.yaml
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(this_file), "..", "common", "run_python_method.R"))
run_python_method("graphcompass", "run_graphcompass.py")
