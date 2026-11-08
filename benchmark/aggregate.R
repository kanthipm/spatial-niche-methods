#!/usr/bin/env Rscript
# Layer 3c: rank methods per dataset x metric and average the ranks (SDMBench style).
#   Rscript benchmark/aggregate.R [benchmark/results/metrics.csv]
# Writes benchmark/results/per_dataset.csv (mean over seeds and samples), ranks.csv, summary.csv, summary.md,
# ranks_heatmap.png. Only methods x datasets that ran are ranked; a method missing a dataset gets no rank there.
suppressPackageStartupMessages({ library(data.table); library(yaml) })
args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- normalizePath(file.path(dirname(script), ".."))
res_dir <- file.path(root, "benchmark", "results")
metrics_file <- if (length(args)) args[1] else file.path(res_dir, "metrics.csv")
m <- fread(metrics_file)
ds_file <- file.path(dirname(metrics_file), "downstream.csv")   # label-free metrics (downstream_metrics.py), joined by run
if (file.exists(ds_file)) {
  keep <- intersect(c("run_dir", "marker_frac", "markers_median", "marker_unique", "program_r2_niche", "program_gain_celltype",
                      "program_gain_spatial", "repro_frac", "repro_jaccard", "repro_corr"), names(fread(ds_file, nrows = 0)))
  d <- fread(ds_file)[, keep, with = FALSE]
  m <- merge(m, d, by = "run_dir", all.x = TRUE)
}

# metric -> direction (higher / lower is better); descriptive columns are reported but not ranked
# dimensions are reported separately (accuracy = reference labels, coarse and fine; biological = label-free validity;
# spatial; robustness; cost); the overall mean rank is for reference only, not the verdict
dirs <- c(ari = "higher", nmi = "higher", ami = "higher", macro_f1 = "higher",
          ari_fine = "higher", nmi_fine = "higher", ami_fine = "higher", macro_f1_fine = "higher",
          chaos = "lower", pas = "lower", emb_silhouette = "higher", stability_ari = "higher", runtime_sec = "lower",
          marker_frac = "higher", marker_unique = "higher", program_r2_niche = "higher", program_gain_celltype = "higher",
          program_gain_spatial = "higher", repro_frac = "higher", repro_jaccard = "higher", repro_corr = "higher")
groups <- c(ari = "accuracy", nmi = "accuracy", ami = "accuracy", macro_f1 = "accuracy",
            ari_fine = "accuracy_fine", nmi_fine = "accuracy_fine", ami_fine = "accuracy_fine", macro_f1_fine = "accuracy_fine",
            chaos = "spatial", pas = "spatial", emb_silhouette = "spatial", stability_ari = "robustness", runtime_sec = "cost",
            marker_frac = "biological", marker_unique = "biological", program_r2_niche = "biological", program_gain_celltype = "biological",
            program_gain_spatial = "biological", repro_frac = "biological", repro_jaccard = "biological", repro_corr = "biological")
present <- intersect(names(dirs), names(m))
descr <- intersect(c("n_cells", "n_clusters", "cluster_balance", "ct_ari", "ct_entropy", "markers_median"), names(m))

# 1. mean over seeds and samples -> one row per method x dataset
per_ds <- m[, lapply(.SD, function(x) mean(as.numeric(x), na.rm = TRUE)), by = .(method, dataset), .SDcols = c(present, descr)]
per_ds[, n_runs := m[, .N, by = .(method, dataset)]$N]
fwrite(per_ds, file.path(res_dir, "per_dataset.csv"))

# 2. rank within each dataset x metric (1 = best); ties share the average rank
long <- melt(per_ds, id.vars = c("method", "dataset"), measure.vars = present, variable.name = "metric", value.name = "value")
long <- long[!is.na(value)]
long[, metric := as.character(metric)]
long[, rank := if (dirs[metric[1]] == "higher") frank(-value, ties.method = "average") else frank(value, ties.method = "average"), by = .(dataset, metric)]
long[, group := groups[metric]]
fwrite(long, file.path(res_dir, "ranks.csv"))

# 3. summary: mean rank per method overall and per metric group
summ <- long[, .(mean_rank = mean(rank), n_metrics = .N), by = method][order(mean_rank)]
by_group <- dcast(long[, .(r = mean(rank)), by = .(method, group)], method ~ group, value.var = "r")
summ <- merge(summ, by_group, by = "method", all.x = TRUE)[order(mean_rank)]
fwrite(summ, file.path(res_dir, "summary.csv"))

md <- c("# Benchmark summary", "", sprintf("Metrics file: `%s`; %d runs, %d methods, %d datasets.", basename(metrics_file), nrow(m), uniqueN(m$method), uniqueN(m$dataset)),
        "", "Mean rank per evaluation dimension (1 = best): accuracy (reference labels), accuracy_fine, biological (label-free validity), spatial, robustness, cost. `mean_rank` pools every dataset x metric pair and is for reference only.", "",
        paste0("| ", paste(names(summ), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(summ)), collapse = "|"), "|"),
        summ[, do.call(paste, c(lapply(.SD, function(x) if (is.numeric(x)) sprintf("%.2f", x) else x), sep = " | "))][] |> (\(x) paste0("| ", x, " |"))(),
        "", "## Per dataset (mean over seeds and samples)", "")
for (ds in unique(per_ds$dataset)) {
  t <- per_ds[dataset == ds, c("method", present, descr, "n_runs"), with = FALSE][order(method)]
  md <- c(md, sprintf("### %s", ds), "", paste0("| ", paste(names(t), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(t)), collapse = "|"), "|"),
          t[, do.call(paste, c(lapply(.SD, function(x) if (is.numeric(x)) sprintf("%.3f", x) else x), sep = " | "))] |> (\(x) paste0("| ", x, " |"))(), "")
}
writeLines(md, file.path(res_dir, "summary.md"))

# 4. heat map of ranks (method x dataset:metric)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  long[, col := paste(dataset, metric, sep = "\n")]
  long[, method := factor(method, levels = rev(summ$method))]
  p <- ggplot(long, aes(col, method, fill = rank)) + geom_tile() + geom_text(aes(label = sprintf("%.1f", rank)), size = 3) +
    scale_fill_gradient(low = "#2c7bb6", high = "#fdae61", name = "rank") +
    labs(x = NULL, y = NULL, title = "Rank per dataset x metric (1 = best)") + theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(res_dir, "ranks_heatmap.png"), p, width = 2 + 0.9 * uniqueN(long$col), height = 1.5 + 0.4 * uniqueN(long$method), dpi = 150, limitsize = FALSE)
}
cat(sprintf("summary written to %s\n", file.path("benchmark", "results")))
print(summ)
