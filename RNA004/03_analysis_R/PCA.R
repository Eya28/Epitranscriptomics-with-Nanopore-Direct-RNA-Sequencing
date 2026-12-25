#!/usr/bin/env Rscript
# QC for RNA004 DSS input: PCA of the beta matrix.
# DSS files are 4 cols (chr, pos, N, X), space-separated, no header.
# chr is the GENCODE transcript FASTA header: ENST..|ENSG..|..|..|..|..|len|biotype|

library(data.table)
library(ggplot2)
library(ggrepel)

dir_in  <- "/path/to/output/dss_input"
dir_out <- "/path/to/output/data_analysis_R/QC"

# rerun per modification: a=m6A  m=5mC  19229=2OmeG  17802=pseU
# 17596=inosine  19228=2OmeC  69426=2OmeA  19227=2OmeU
modtype  <- "a"
modlabel <- "m6A"

cov_floor   <- 5   # matches DSS extraction
beta_shrink <- TRUE   # (X+0.5)/(N+1); FALSE for raw X/N

samples <- list(
  S01         = c("S01_R4",     "S01_R5",     "S01_R7"),
  S04 = c("S04_R5", "S04_R6", "S04_R7"),
  S05 = c("S05_R4", "S05_R5", "S05_R7"),
  S02  = c("S02_R5",  "S02_R6",  "S02_R7"),
  S03  = c("S03_R5",  "S03_R6",  "S03_R7"),
  T1       = c("T1_R7",   "T1_R4",   "T1_R5"),
  T2       = c("T2_R4",    "T2_R5",    "T2_R7"),
  T3    = c("T3_R5","T3_R4","T3_R7"))

group_ko        <- c("S01", "S02", "S03", "S04", "S05")
group_treatment <- c("T1", "T2", "T3")

cond_colors <- c(
  S01 = "#0072B2", S04 = "#E69F00", S05 = "#D55E00",
  S02 = "#CC79A7", S03 = "#F0E442", T1 = "#56B4E9",
  T2 = "#009E73", T3 = "#999999")

cond_labels <- c(
  S01 = "S01", S04 = "S04", S05 = "S05",
  S02 = "S02", S03 = "S03", T1 = "T1",
  T2 = "T2", T3 = "T3")

cond_short <- c(
  S01 = "S01", S04 = "S04", S05 = "S05",
  S02 = "S02", S03 = "S03", T1 = "T1",
  T2 = "T2", T3 = "T3")

font_family <- "Liberation Sans"
fig_dpi     <- 200

theme_qc <- function() {
  theme_bw(base_size = 26, base_family = font_family) +
    theme(
      plot.title          = element_text(face = "bold", size = 32, hjust = 0.5),
      plot.title.position = "plot",
      axis.title          = element_text(size = 28),
      axis.text           = element_text(size = 22),
      legend.title        = element_text(size = 24),
      legend.text         = element_text(size = 22),
      panel.grid.minor    = element_blank(),
      legend.key          = element_blank(),
      plot.margin         = margin(14, 22, 14, 18))
}

out_mod <- file.path(dir_out, modlabel)
dir.create(out_mod, recursive = TRUE, showWarnings = FALSE)

file_for <- function(s) file.path(dir_in, sprintf("%s_dss_%s.txt", s, modtype))

# pull field i from "ENST..|ENSG..|..|..|..|..|len|biotype|"
chr_field <- function(chr, i)
  vapply(strsplit(chr, "|", fixed = TRUE),
         function(p) if (length(p) >= i) p[i] else NA_character_,
         character(1))

all_samples <- unlist(samples, use.names = FALSE)
sample2cond <- setNames(rep(names(samples), lengths(samples)), all_samples)

# ---- load every sample ----
raw <- vector("list", length(all_samples))
names(raw) <- all_samples
for (s in all_samples) {
  fp <- file_for(s)
  if (!file.exists(fp)) stop("file not found: ", fp)
  dt <- fread(fp, header = FALSE, sep = " ", col.names = c("chr", "pos", "N", "X"))
  if (anyDuplicated(dt, by = c("chr", "pos")))
    dt <- dt[, .(N = sum(N), X = sum(X)), by = .(chr, pos)]
  raw[[s]] <- dt
}

# ---- PCA ----
# merge on (chr,pos), keep sites covered in all samples, return beta matrix
build_beta <- function(samples) {
  lst <- lapply(samples, function(s) {
    d <- copy(raw[[s]])
    setnames(d, c("N", "X"), paste0(s, c("_N", "_X")))
    setkey(d, chr, pos)
    d
  })
  m <- Reduce(function(a, b) merge(a, b, all = TRUE, by = c("chr", "pos")), lst)

  Nm <- as.matrix(m[, paste0(samples, "_N"), with = FALSE]); Nm[is.na(Nm)] <- 0
  Xm <- as.matrix(m[, paste0(samples, "_X"), with = FALSE]); Xm[is.na(Xm)] <- 0
  colnames(Nm) <- colnames(Xm) <- samples

  keep <- rowSums(Nm >= cov_floor) == length(samples)
  Nm <- Nm[keep, , drop = FALSE]
  Xm <- Xm[keep, , drop = FALSE]
  if (beta_shrink) (Xm + 0.5) / (Nm + 1) else Xm / Nm
}

pca_group <- function(conditions, tag, title) {
  samples <- unlist(samples[conditions], use.names = FALSE)
  cond_of <- sample2cond[samples]
  rep_ix  <- ave(seq_along(samples), cond_of, FUN = seq_along)
  labs    <- sprintf("%s.r%d", cond_short[cond_of], rep_ix)

  beta <- build_beta(samples)

  x  <- t(beta)                                  # samples x sites
  v  <- apply(x, 2, var)
  x  <- x[, is.finite(v) & v > 0, drop = FALSE]
  pc <- prcomp(x, center = TRUE, scale. = TRUE)
  ve <- pc$sdev^2 / sum(pc$sdev^2) * 100

  df <- data.frame(
    PC1 = pc$x[, 1], PC2 = pc$x[, 2],
    condition = factor(cond_of, levels = conditions),
    replicate = factor(rep_ix),
    label = labs)

  p <- ggplot(df, aes(PC1, PC2)) +
    geom_point(aes(colour = condition, shape = replicate),
               size = 6, stroke = 1.3, alpha = 0.85) +
    geom_text_repel(aes(label = label), size = 6.5, family = font_family,
                    max.overlaps = Inf, seed = 1, min.segment.length = 0,
                    box.padding = 0.7, point.padding = 0.3, force = 3,
                    force_pull = 0.5, segment.size = 0.3, segment.alpha = 0.6) +
    scale_colour_manual(values = cond_colors[conditions],
                        labels = cond_labels[conditions], name = "Condition") +
    scale_shape_manual(values = c(16, 17, 15, 3, 7, 8), name = "Replicate") +
    labs(title = title,
         x = sprintf("PC1 (%.1f%%)", ve[1]),
         y = sprintf("PC2 (%.1f%%)", ve[2])) +
    theme_qc()
  ggsave(file.path(out_mod, sprintf("pca_%s_group_%s.png", modlabel, tag)),
         p, width = 14, height = 11, dpi = fig_dpi)

  k  <- min(6, length(ve))
  sc <- data.frame(PC = factor(paste0("PC", 1:k), levels = paste0("PC", 1:k)),
                   ve = ve[1:k])
  ps <- ggplot(sc, aes(PC, ve, group = 1)) +
    geom_col(fill = "#0072B2") + geom_line() + geom_point() +
    labs(title = sprintf("Variance explained \u2014 %s (%s)", modlabel, tag),
         x = NULL, y = "Variance explained (%)") +
    theme_qc()
  ggsave(file.path(out_mod, sprintf("pca_%s_group_%s_scree.png", modlabel, tag)),
         ps, width = 8, height = 5.5, dpi = fig_dpi)
}

pca_group(group_ko,        "KO",
          sprintf("PCA of %s beta \u2014 S01 vs S02 vs S04", modlabel))
pca_group(group_treatment, "treatment",
          sprintf("PCA of %s beta \u2014 T1 vs T2 vs T3", modlabel))

# ---- summary ----
per_samp <- rbindlist(lapply(all_samples, function(s) {
  d  <- raw[[s]][N >= cov_floor]
  tx <- chr_field(d$chr, 1)
  data.table(sample = s, sites = nrow(d), tx = uniqueN(tx))
}))
per_samp <- per_samp[match(all_samples, sample)]
summ <- c(
  sprintf("qc_replicates summary | modification: %s", modlabel),
  sprintf("coverage floor: N >= %d | beta = %s", cov_floor,
          if (beta_shrink) "(X+0.5)/(N+1)" else "X/N"),
  "",
  "sites detected per sample (N >= cov_floor):",
  sprintf("  %-14s %9d sites  %7d transcripts", per_samp$sample, per_samp$sites, per_samp$tx))
writeLines(summ, file.path(out_mod, sprintf("qc_summary_%s.txt", modlabel)))
