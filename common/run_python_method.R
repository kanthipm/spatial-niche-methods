# Shared launcher: run a Python method script inside its own virtual environment from R.
# Used by graphcompass/run_graphcompass.R and nichecompass/run_nichecompass.R.
# The venv python is located at envs/<method>/Scripts/python.exe (Windows) or envs/<method>/bin/python,
# or override with the environment variable <METHOD>_PYTHON (e.g. GRAPHCOMPASS_PYTHON).

run_python_method <- function(method, script, args = commandArgs(trailingOnly = TRUE)) {
  this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  repo_root <- normalizePath(file.path(dirname(this_file), ".."), mustWork = TRUE)
  env_var <- paste0(toupper(method), "_PYTHON")
  python <- Sys.getenv(env_var, unset = "")
  if (python == "") {
    cands <- file.path(repo_root, "envs", method, c("Scripts/python.exe", "bin/python"))
    python <- cands[file.exists(cands)][1]
  }
  if (is.na(python) || !file.exists(python))
    stop(sprintf("Python environment for %s not found. Run scripts/setup_python_envs.ps1 (or .sh), or set %s", method, env_var))
  script_path <- file.path(repo_root, method, script)
  if (!file.exists(script_path)) stop("script not found: ", script_path)
  if (!any(grepl("^--config", args))) stop("usage: Rscript ", method, "/run_", method, ".R --config <yaml> [--run_id <id>]")
  # resolve a relative --config against the caller's working directory
  i <- which(args == "--config")
  if (length(i) && i < length(args)) args[i + 1] <- normalizePath(args[i + 1], mustWork = TRUE)
  cat(sprintf("[%s] %s %s %s\n", method, python, script_path, paste(args, collapse = " ")))
  Sys.setenv(PYTHONUTF8 = "1", PYTHONIOENCODING = "utf-8")   # unicode-safe console output on Windows
  status <- system2(python, c(shQuote(script_path), args), stdout = "", stderr = "")
  if (status != 0) stop(sprintf("%s exited with status %d (see messages above)", method, status))
  invisible(status)
}
