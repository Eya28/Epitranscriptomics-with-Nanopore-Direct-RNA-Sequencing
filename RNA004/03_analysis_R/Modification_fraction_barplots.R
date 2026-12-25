#!/usr/bin/env Rscript
# Mean modification-fraction bar plots (one per modification).

library(data.table)
library(dplyr)
library(ggplot2)

dir_general <- "/path/to/output/dss_input"
dir_drach   <- "/path/to/output/dss_input_DRACH"
dir_out     <- "/path/to/output/data_analysis_R/probability_fraction"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

samples <- list(
  S01         = c("S01_R4",     "S01_R5",     "S01_R7"),
  S02  = c("S02_R5",  "S02_R6",  "S02_R7"),
  S03  = c("S03_R5",  "S03_R6",  "S03_R7"),
  S04 = c("S04_R5", "S04_R6", "S04_R7"),
  S05 = c("S05_R4", "S05_R5", "S05_R7"),
  T1       = c("T1_R7",   "T1_R4",   "T1_R5"),
  T2       = c("T2_R4",    "T2_R5",    "T2_R7"),
  T3    = c("T3_R5","T3_R4","T3_R7"))

cond_order <- c("S01", "S02", "S03", "S04", "S05",
                "T1", "T2", "T3")

cond_colors <- c(S01 = "#0072B2", S02 = "#CC79A7", S03 = "#F0E442",
                 S04 = "#E69F00", S05 = "#D55E00", T1 = "#56B4E9",
                 T2 = "#009E73", T3 = "#999999")
cond_labels <- c(S01 = "S01", S02 = "S02", S03 = "S03",
                 S04 = "S04", S05 = "S05",
                 T1 = "T1", T2 = "T2", T3 = "T3")

mods <- c("19228" = "2OmeC", "19229" = "2OmeG", "17802" = "pseU", "19227" = "2OmeU")

rep_fraction <- function(file_path) {
  if (!file.exists(file_path)) return(NA_real_)
  # force sep=" ": transcript IDs contain "|"
  d <- fread(file_path, header = FALSE, sep = " ")
  setnames(d, 1:4, c("chr", "pos", "N", "X"))
  d <- d[N >= 5]
  if (nrow(d) == 0) return(NA_real_)
  mean(d$X / d$N)
}

make_plot <- function(dir, file_of, plot_title, out_file) {
  rows <- list()
  for (cond in cond_order)
    for (prefix in samples[[cond]]) {
      val <- rep_fraction(file.path(dir, file_of(prefix)))
      if (!is.na(val)) rows[[length(rows) + 1]] <-
          data.frame(condition = cond, replicate = prefix, frac = val)
    }
  rep_data <- do.call(rbind, rows)
  if (is.null(rep_data) || nrow(rep_data) == 0) return(invisible())
  rep_data$condition <- factor(rep_data$condition, levels = cond_order)

  summary <- rep_data %>%
    group_by(condition) %>%
    summarise(mean = mean(frac), se = sd(frac) / sqrt(n()), .groups = "drop")
  summary$se[is.na(summary$se)] <- 0

  conds_here <- levels(droplevels(summary$condition))

  p <- ggplot(summary, aes(condition, fill = condition, colour = condition)) +
    geom_violin(data = rep_data, aes(y = frac), alpha = 0.2, width = 0.6) +
    geom_col(aes(y = mean), alpha = 0.6, width = 0.5) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se),
                  width = 0.15, linewidth = 1, colour = "black") +
    geom_jitter(data = rep_data, aes(y = frac),
                width = 0.08, height = 0, size = 4, colour = "black", alpha = 0.3) +
    scale_fill_manual(values = cond_colors, limits = conds_here) +
    scale_colour_manual(values = cond_colors, limits = conds_here) +
    scale_x_discrete(labels = cond_labels, limits = conds_here) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
    labs(title = plot_title, x = NULL, y = "Mean fraction (X/N)") +
    theme_bw() +
    theme(legend.position = "none",
          plot.title   = element_text(face = "bold", hjust = 0.5, size = 34),
          axis.text.x  = element_text(angle = 45, hjust = 1, size = 28),
          axis.text.y  = element_text(size = 26),
          axis.title.y = element_text(size = 34, margin = margin(r = 15)),
          panel.grid.major.x = element_blank(),
          plot.margin  = margin(15, 25, 15, 25))

  ggsave(out_file, p, width = 14, height = 9, dpi = 300)
}

for (code in names(mods)) {
  name <- mods[[code]]
  make_plot(dir_general,
            function(prefix) sprintf("%s_dss_%s.txt", prefix, code),
            paste0("Mean ", name, " modification fraction"),
            file.path(dir_out, sprintf("Fraction_%s_%s.png", name, code)))
}

make_plot(dir_drach,
          function(prefix) sprintf("%s_dorado_dss_a_drach.txt", prefix),
          "Mean m6A (DRACH)\nmodification fraction",
          file.path(dir_out, "Fraction_m6A-DRACH_a_drach.png"))
