#!/usr/bin/env Rscript
# Metagene / metatranscript distribution of m6A sites on a normalized 5'UTR/CDS/3'UTR axis.

library(data.table)
library(dplyr)
library(ggplot2)
library(ensembldb)
library(GenomicFeatures)
library(EnsDb.Hsapiens.v86)

dir_in  <- "/path/to/output/dss_input"
dir_out <- "/path/to/output/data_analysis_R/metagene"

file_pattern <- "{sample}_dss_{modtype}.txt"
has_header <- FALSE

mod_types <- c(a = "m6A")

samples <- list(
  S01         = c("S01_R4", "S01_R5", "S01_R7"),
  S04 = c("S04_R5", "S04_R6", "S04_R7"),
  S05 = c("S05_R4", "S05_R5", "S05_R7"),
  S02  = c("S02_R5",  "S02_R6",  "S02_R7"),
  S03  = c("S03_R5",  "S03_R6",  "S03_R7"),
  T1       = c("T1_R7",   "T1_R4",   "T1_R5"),
  T2       = c("T2_R4",    "T2_R5",    "T2_R7"),
  T3    = c("T3_R5","T3_R4","T3_R7"))

mod_ratio_thresh <- 0.5
min_cov <- 5
draw_boundaries <- TRUE

cond_colors <- c(
  S01="#0072B2", S04="#E69F00", S05="#D55E00",
  S02="#CC79A7", S03="#F0E442", T1="#56B4E9",
  T2="#009E73", T3="#999999")

cond_labels <- c(
  S01="S01", S04="S04", S05="S05",
  S02="S02", S03="S03",
  T1="T1", T2="T2", T3="T3")

cond_groups <- list(
  "S01 vs S02"        = c("S01", "S02", "S03"),
  "S01 vs S04"       = c("S01", "S04", "S05"),
  "S01 vs S02+S04"   = c("S01", "S02", "S03", "S04", "S05"),
  "T1 vs T2"         = c("T1", "T2"),
  "T1 vs T3"     = c("T1", "T3"),
  "T1 vs T2+T3" = c("T1", "T2", "T3"))

theme_set(
  theme_bw(base_size = 26) +
    theme(text = element_text(family = "Liberation Sans"),
          plot.title = element_text(face = "bold", size = 32, hjust = 0.5,
                                     margin = margin(b = 12)),
          plot.title.position = "plot",
          axis.title = element_text(size = 28),
          axis.title.y = element_text(margin = margin(r = 12)),
          axis.text = element_text(size = 22),
          strip.text = element_text(size = 22, face = "bold"),
          legend.title = element_text(size = 24),
          legend.text = element_text(size = 22),
          legend.key.size = unit(1.1, "cm"),
          plot.margin = margin(14, 22, 14, 18),
          legend.position = "right"))

dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)


clean_tx_id <- function(x) sub("\\.\\d+$", "", sub("\\|.*$", "", x))

load_one <- function(sample, modtype) {
  fpath <- file.path(dir_in, sub("\\{modtype\\}", modtype,
                                  sub("\\{sample\\}", sample, file_pattern)))
  if (!file.exists(fpath)) stop("File not found: ", fpath)
  skip_n <- if (has_header) 1L else 0L
  dt <- fread(fpath, sep = "\t", skip = skip_n, header = FALSE)
  if (ncol(dt) < 4) dt <- fread(fpath, sep = " ", skip = skip_n, header = FALSE)
  setnames(dt, 1:4, c("chr", "pos", "N", "X"))
  dt[, sample := sample]
  dt
}

# 5'UTR -> [0,1], CDS -> [1,2], 3'UTR -> [2,3]
normalize_position_vec <- function(pos, utr5, cds, utr3) {
  out <- rep(NA_real_, length(pos))
  cds_start  <- utr5
  utr3_start <- utr5 + cds
  in5 <- pos < cds_start  & utr5 > 0
  inC <- !in5 & pos < utr3_start & cds > 0
  in3 <- !in5 & !inC & utr3 > 0
  out[in5] <- pos[in5] / utr5[in5]
  out[inC] <- 1 + (pos[inC] - cds_start[inC]) / cds[inC]
  out[in3] <- 2 + (pos[in3] - utr3_start[in3]) / utr3[in3]
  out
}

metagene_theme_layers <- function() {
  list(
    if (draw_boundaries)
      geom_vline(xintercept = c(1, 2), linetype = "dashed",
                 colour = "grey50", linewidth = 0.4),
    scale_x_continuous(breaks = c(0.5, 1.5, 2.5),
                       labels = c("5' UTR", "CDS", "3' UTR"),
                       limits = c(0, 3), expand = c(0, 0)),
    labs(x = NULL, y = "Density of modified sites"))
}

# exact height geom_density will draw, for shared y-axis across conditions
drawn_peak <- function(v) {
  v <- v[is.finite(v) & v >= 0 & v <= 3]
  if (length(v) < 2) return(0)
  b <- ggplot_build(ggplot(data.frame(x = v), aes(x)) + geom_density())
  max(b$data[[1]]$y, na.rm = TRUE)
}

save_plot <- function(p, stem, w = 7, h = 5)
  ggsave(paste0(stem, ".png"), p, width = w, height = h, dpi = 200)



# Ensembl region lengths 

regions <- transcriptLengths(EnsDb.Hsapiens.v86, with.utr5_len = TRUE, with.utr3_len = TRUE) |>
  as_tibble() |>
  rename(transcript_id = tx_id) |>
  mutate(cds_len = tx_len - utr5_len - utr3_len) |>
  select(transcript_id, utr5_len, cds_len, utr3_len) |>
  mutate(across(c(utr5_len, cds_len, utr3_len), ~ ifelse(is.na(.x) | .x < 0, 0, .x))) |>
  as.data.table()

# transcriptLengths can return duplicate tx_ids; collapse to avoid many-to-many merge
regions <- unique(regions, by = "transcript_id")
setkey(regions, transcript_id)


build_meta_df <- function(modtype, mod_label) {
  all_samples <- unlist(samples, use.names = FALSE)
  dt <- rbindlist(lapply(all_samples, load_one, modtype = modtype))

  dt <- dt[N >= min_cov]
  dt[, mod_ratio := X / N]
  dt <- dt[mod_ratio > mod_ratio_thresh]

  dt[, transcript_id := clean_tx_id(chr)]
  meta <- merge(dt, as.data.table(regions), by = "transcript_id")

  meta[, meta_pos := normalize_position_vec(pos, utr5_len, cds_len, utr3_len)]
  meta <- meta[is.finite(meta_pos) & meta_pos >= 0 & meta_pos <= 3]

  cond_map <- as.data.table(stack(samples))
  setnames(cond_map, c("sample", "condition"))
  meta <- merge(meta, cond_map, by = "sample")
  meta[, condition := factor(condition, levels = names(samples))]
  meta[]
}

summarize_mod <- function(modtype, mod_label) {
  cond_map <- data.table(
    sample    = unlist(samples, use.names = FALSE),
    condition = rep(names(samples), lengths(samples)))

  per_sample <- lapply(cond_map$sample, function(s) {
    dt <- load_one(s, modtype)
    n_raw <- nrow(dt)
    n_cov <- sum(dt$N >= min_cov)
    dt <- dt[N >= min_cov]
    dt[, mod_ratio := X / N]
    dt <- dt[mod_ratio > mod_ratio_thresh]
    n_pass <- nrow(dt)

    dt[, transcript_id := clean_tx_id(chr)]
    m <- merge(dt, as.data.table(regions), by = "transcript_id")
    m[, meta_pos := normalize_position_vec(pos, utr5_len, cds_len, utr3_len)]
    m <- m[!is.na(meta_pos)]
    n_meta <- nrow(m)

    reg <- cut(m$meta_pos, breaks = c(-Inf, 1, 2, Inf),
               labels = c("UTR5", "CDS", "UTR3"), right = FALSE)
    data.table(
      modtype = modtype, modification = mod_label, sample = s,
      n_sites_raw = n_raw, n_sites_cov = n_cov,
      n_sites_pass_ratio = n_pass, n_sites_mapped = n_meta,
      pct_mapped_of_pass = ifelse(n_pass > 0, 100 * n_meta / n_pass, NA_real_),
      pct_UTR5 = ifelse(n_meta > 0, 100 * sum(reg == "UTR5") / n_meta, NA_real_),
      pct_CDS  = ifelse(n_meta > 0, 100 * sum(reg == "CDS")  / n_meta, NA_real_),
      pct_UTR3 = ifelse(n_meta > 0, 100 * sum(reg == "UTR3") / n_meta, NA_real_),
      median_mod_ratio = ifelse(n_meta > 0, median(m$mod_ratio), NA_real_),
      mean_mod_ratio   = ifelse(n_meta > 0, mean(m$mod_ratio),   NA_real_),
      median_meta_pos  = ifelse(n_meta > 0, median(m$meta_pos),  NA_real_))
  })
  out <- rbindlist(per_sample)
  out <- merge(cond_map, out, by = "sample")
  setcolorder(out, c("modtype", "modification", "condition", "sample"))
  out[order(match(condition, names(samples)), sample)]
}





summary_rows <- list()

for (modtype in names(mod_types)) {
  mod_label <- mod_types[[modtype]]
  summary_rows[[mod_label]] <- summarize_mod(modtype, mod_label)

  meta <- build_meta_df(modtype, mod_label)
  if (nrow(meta) == 0) next

  out_mod <- file.path(dir_out, mod_label)
  dir.create(out_mod, recursive = TRUE, showWarnings = FALSE)

  # shared y-axis: tallest condition's density peak sets the ceiling
  y_peaks <- meta[, .(peak = drawn_peak(meta_pos)), by = condition]
  y_max <- max(y_peaks$peak, 0, na.rm = TRUE)

  # (a) individual per-condition files
  out_ind <- file.path(out_mod, "by_condition")
  dir.create(out_ind, recursive = TRUE, showWarnings = FALSE)
  for (cond in levels(meta$condition)) {
    d_cond <- meta[condition == cond & is.finite(meta_pos) & meta_pos >= 0 & meta_pos <= 3]
    if (nrow(d_cond) == 0) next
    cond_lab <- cond_labels[cond]; if (is.na(cond_lab)) cond_lab <- cond
    col_c <- cond_colors[cond];    if (is.na(col_c))    col_c <- "#333333"

    p <- ggplot(d_cond, aes(meta_pos)) +
      geom_density(fill = col_c, colour = col_c, alpha = 0.5, linewidth = 1.0) +
      metagene_theme_layers() +
      coord_cartesian(ylim = c(0, y_max)) +
      labs(title = sprintf("%s \u2014 %s", mod_label, cond_lab))
    save_plot(p, file.path(out_ind, sprintf("metagene_%s_%s", mod_label, cond)), w = 9, h = 6.5)
  }

  # (b) faceted grid
  p <- ggplot(meta, aes(meta_pos, fill = condition, colour = condition)) +
    geom_density(alpha = 0.4, linewidth = 0.7) +
    metagene_theme_layers() +
    scale_fill_manual(values = cond_colors, guide = "none") +
    scale_colour_manual(values = cond_colors, guide = "none") +
    facet_wrap(~ condition, scales = "free_y", labeller = as_labeller(cond_labels)) +
    labs(title = sprintf("Metatranscript %s distribution by condition", mod_label))
  save_plot(p, file.path(out_mod, sprintf("metagene_%s_by_condition", mod_label)), w = 18, h = 12)

  # (c) combined overlay (line-only so 8 curves stay distinguishable)
  p <- ggplot(meta, aes(meta_pos, colour = condition)) +
    geom_density(fill = NA, linewidth = 1.1, alpha = 0.85, key_glyph = "path") +
    metagene_theme_layers() +
    scale_colour_manual(values = cond_colors, name = "Condition", labels = cond_labels) +
    labs(title = sprintf("Metatranscript %s distribution", mod_label))
  save_plot(p, file.path(out_mod, sprintf("metagene_%s_combined", mod_label)), w = 11, h = 7)

  # (d) grouped overlays
  for (grp_name in names(cond_groups)) {
    grp_conds <- cond_groups[[grp_name]]
    grp_conds <- grp_conds[grp_conds %in% levels(meta$condition)]
    d_grp <- meta[condition %in% grp_conds]
    if (nrow(d_grp) == 0) next
    d_grp[, condition := factor(condition, levels = grp_conds)]
    grp_slug <- gsub("[^A-Za-z0-9]+", "_", grp_name)

    p <- ggplot(d_grp, aes(meta_pos, colour = condition)) +
      geom_density(fill = NA, linewidth = 1.2, alpha = 0.9, key_glyph = "path") +
      metagene_theme_layers() +
      scale_colour_manual(values = cond_colors, name = "Condition",
                          labels = cond_labels[grp_conds]) +
      labs(title = sprintf("Metatranscript %s distribution\n%s", mod_label, grp_name))
    save_plot(p, file.path(out_mod, sprintf("metagene_%s_group_%s", mod_label, grp_slug)), w = 11, h = 7)
  }
}




summary_dt <- rbindlist(summary_rows)
num_cols <- c("pct_mapped_of_pass","pct_UTR5","pct_CDS","pct_UTR3",
              "median_mod_ratio","mean_mod_ratio","median_meta_pos")
summary_dt[, (num_cols) := lapply(.SD, function(x) round(x, 3)), .SDcols = num_cols]
fwrite(summary_dt, file.path(dir_out, "metagene_summary_per_sample.csv"))

per_cond <- summary_dt[, .(
  n_samples = .N,
  total_sites_mapped = sum(n_sites_mapped),
  mean_pct_UTR5 = round(mean(pct_UTR5, na.rm = TRUE), 3),
  mean_pct_CDS  = round(mean(pct_CDS,  na.rm = TRUE), 3),
  mean_pct_UTR3 = round(mean(pct_UTR3, na.rm = TRUE), 3),
  mean_median_ratio   = round(mean(median_mod_ratio, na.rm = TRUE), 3),
  mean_median_metapos = round(mean(median_meta_pos,  na.rm = TRUE), 3)
), by = .(modtype, modification, condition)][
  order(match(modification, unlist(mod_types)), match(condition, names(samples)))]

fwrite(per_cond, file.path(dir_out, "metagene_summary_per_condition.csv"))
