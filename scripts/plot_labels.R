#!/usr/bin/env Rscript
# Draw a tissue map from a run folder that follows the output contract (labels.csv + coordinates.csv).
#   Rscript scripts/plot_labels.R outputs/banksy/<run_id> [label_column] [out.png]
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: plot_labels.R <run_dir> [label_column] [out.png]")
run_dir <- args[1]
lab <- fread(file.path(run_dir, "labels.csv"))
co <- fread(file.path(run_dir, "coordinates.csv"))
col <- if (length(args) >= 2) args[2] else "label"
out <- if (length(args) >= 3) args[3] else file.path(run_dir, paste0("map_", col, ".png"))
d <- merge(lab, co, by = "cell_id")
xcol <- intersect(c("x", "sdimx"), names(d))[1]; ycol <- intersect(c("y", "sdimy"), names(d))[1]
d$lab <- factor(d[[col]])
p <- ggplot(d, aes(.data[[xcol]], .data[[ycol]], colour = lab)) + geom_point(size = 0.3) + coord_equal() +
  theme_minimal() + labs(colour = col, title = basename(run_dir)) + guides(colour = guide_legend(override.aes = list(size = 3)))
ggsave(out, p, width = 10, height = 8, dpi = 110)
print(table(d$lab))
cat("wrote", out, "\n")
