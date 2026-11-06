#!/usr/bin/env Rscript
# R entry point for NicheCompass: launches nichecompass/run_nichecompass.py inside envs/nichecompass.
#   Rscript nichecompass/run_nichecompass.R --config config/nichecompass_example.yaml
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(this_file), "..", "common", "run_python_method.R"))
run_python_method("nichecompass", "run_nichecompass.py")
