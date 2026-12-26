# DSS DML + DMR analysis for all modification types
# 7 conditions x 3 reps, two-group contrasts, no smoothing
# input: per-sample 4-col files (chr pos N X) from dss_input.sh

DIR_IN  <- "/path/to/output/dss_input"
DIR_OUT <- "/path/to/output/data_analysis_R/dss_test_output"

FILE_PATTERN  <- "{sample}_dss_{modtype}.txt"
DSS_COL_NAMES <- c("chr", "pos", "N", "X")
HAS_HEADER    <- FALSE

SAMPLES <- list(
  S01            = c("S01_R4", "S01_R5", "S01_R7"),
  S04    = c("S04_R5",   "S04_R6",   "S04_R7"),
  S05    = c("S05_R4",   "S05_R5",   "S05_R7"),
  S02     = c("S02_R5",    "S02_R6",    "S02_R7"),
  S03     = c("S03_R5",    "S03_R6",    "S03_R7"),
  T1          = c("T1_R7",  "T1_R4",    "T1_R5"),
  T2          = c("T2_R4", "T2_R5", "T2_R7"),
  T3       = c("T3_R5", "T3_R4", "T3_R7"))

# T2 keys use a valid R name; data file names still use the T2 prefix

CONTRASTS <- list(
  list(name = "S04_vs_WT",    group1 = "S04", group2 = "S01"),
  list(name = "S05_vs_WT",    group1 = "S05", group2 = "S01"),
  list(name = "S02_vs_WT",     group1 = "S02",  group2 = "S01"),
  list(name = "S03_vs_WT",     group1 = "S03",  group2 = "S01"),
  list(name = "T2_vs_T1",         group1 = "T2",        group2 = "T1"),
  list(name = "T3_vs_T1",     group1 = "T3",     group2 = "T1")
)

MOD_TYPES <- list(
  a       = "m6A",
  m       = "5mC",
  `19229` = "2OmeG",
  `17802` = "pseU",
  `17596` = "inosine",
  `19228` = "2OmeC",
  `69426` = "2OmeA",
  `19227` = "2OmeU"
)

MIN_COV              <- 5
MIN_SAMPLES_WITH_COV <- 2     # per group, per contrast
DML_FDR              <- 0.05
DMR_PTHRESH          <- 0.05
SMOOTHING            <- FALSE # smoothing is for contiguous CpG blocks, not sparse RNA sites
N_CORES              <- 6

TOP_N_HEATMAP <- 50
FIG_WIDTH     <- 10
FIG_HEIGHT    <- 8

suppressPackageStartupMessages({
  library(DSS)
  library(bsseq)
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
  library(dplyr)
  library(tidyr)
})

theme_set(
  theme_bw(base_size = 16) +
    theme(text = element_text(family = "Liberation Sans"),
          strip.background = element_rect(fill = "grey92"))
)


get_file_path <- function(sample, modtype) {
  fname <- gsub("\\{sample\\}",  sample,  FILE_PATTERN)
  fname <- gsub("\\{modtype\\}", modtype, fname)
  file.path(DIR_IN, fname)
}

# merge all samples of one mod type: chr, pos, {sample}_N, {sample}_X
load_mod_files <- function(modtype, all_samples) {
  lst <- lapply(all_samples, function(samp) {
    fpath <- get_file_path(samp, modtype)
    if (!file.exists(fpath)) stop(sprintf("File not found: %s", fpath))
    skip_n <- if (HAS_HEADER) 1L else 0L
    dt <- data.table::fread(fpath, sep = "\t", skip = skip_n, header = FALSE)
    if (ncol(dt) < 4) {  # space-separated
      dt <- data.table::fread(fpath, sep = " ", skip = skip_n, header = FALSE)
    }
    data.table::setnames(dt, 1:4, DSS_COL_NAMES)
    data.table::setnames(dt, c("N", "X"), paste0(samp, "_", c("N", "X")))
    data.table::setkey(dt, chr, pos)
    dt
  })
  master <- Reduce(function(a, b) merge(a, b, all = TRUE, by = c("chr", "pos")), lst)
  master[is.na(master)] <- 0
  data.table::setkey(master, chr, pos)
  master
}

get_matrices <- function(master) {
  M_mat   <- as.matrix(master[, grepl("_X$", colnames(master)), with = FALSE])
  Cov_mat <- as.matrix(master[, grepl("_N$", colnames(master)), with = FALSE])
  list(M = M_mat, Cov = Cov_mat)
}

# keep sites with >=1 modified read anywhere and enough coverage in at least
# one of the two groups being compared
filter_sites <- function(M_mat, Cov_mat, group1_samples, group2_samples) {
  n_cols   <- colnames(Cov_mat)
  g1_cols  <- which(sub("_N$", "", n_cols) %in% group1_samples)
  g2_cols  <- which(sub("_N$", "", n_cols) %in% group2_samples)

  is_modified  <- rowSums(M_mat > 0) > 0
  g1_covered   <- rowSums(Cov_mat[, g1_cols, drop = FALSE] >= MIN_COV) >= MIN_SAMPLES_WITH_COV
  g2_covered   <- rowSums(Cov_mat[, g2_cols, drop = FALSE] >= MIN_COV) >= MIN_SAMPLES_WITH_COV

  is_modified & (g1_covered | g2_covered)
}

build_bsseq <- function(M_mat, Cov_mat, chr_vec, pos_vec) {
  snames <- sub("_X$", "", colnames(M_mat))
  colnames(M_mat)   <- NULL
  colnames(Cov_mat) <- NULL
  BSseq(M           = M_mat,
        Cov         = Cov_mat,
        chr         = chr_vec,
        pos         = pos_vec,
        sampleNames = snames)
}

# minlen/minCG = 1 so single-site transcripts are kept;
# dis.merge = 1e9 so sites are never merged across transcripts.
# callDMR errors out when nothing is significant -> NULL
run_dmr <- function(dml_result) {
  tryCatch(
    callDMR(dml_result,
            p.threshold = DMR_PTHRESH,
            minlen      = 1,
            minCG       = 1,
            dis.merge   = 1e9),
    error = function(e) NULL
  )
}

save_csv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(as.data.frame(df), file = path, sep = ",", row.names = FALSE)
}

save_fig <- function(p, path_base, width = FIG_WIDTH, height = FIG_HEIGHT) {
  dir.create(dirname(path_base), recursive = TRUE, showWarnings = FALSE)
  ggsave(paste0(path_base, ".png"), p, width = width, height = height, dpi = 150)
  tryCatch({
    ggsave(paste0(path_base, ".svg"), p, width = width, height = height,
           device = svglite::svglite)
  }, error = function(e) {
    svg(paste0(path_base, ".svg"), width = width, height = height)
    print(p)
    dev.off()
  })
}


make_volcano <- function(dml_result, contrast_name, mod_label) {
  df <- as.data.frame(dml_result)

  # DSS: diff = mu1 - mu2 (perturbation - reference)
  df$significant <- df$fdr < DML_FDR
  df$neg_log10_p <- -log10(df$pval + 1e-300)

  n_sig <- sum(df$significant, na.rm = TRUE)
  n_up  <- sum(df$significant & df$diff > 0, na.rm = TRUE)
  n_dn  <- sum(df$significant & df$diff < 0, na.rm = TRUE)

  ggplot(df, aes(x = diff, y = neg_log10_p, colour = significant)) +
    geom_point(alpha = 0.5, size = 0.8) +
    scale_colour_manual(
      values = c("FALSE" = "grey70", "TRUE" = "#E63946"),
      labels = c("FALSE" = "Not significant", "TRUE" = sprintf("FDR < %.2f", DML_FDR)),
      name   = NULL
    ) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "black", linewidth = 0.4) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40",
               linewidth = 0.4) +
    annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 1.5,
             label = sprintf("↑ %d  |  ↓ %d  |  total sig: %d", n_up, n_dn, n_sig),
             size = 4, colour = "grey30") +
    labs(
      title    = sprintf("%s — %s", mod_label, contrast_name),
      subtitle = sprintf("n = %d sites tested", nrow(df)),
      x        = expression(Delta ~ "modification rate (group1 \u2212 group2)"),
      y        = expression(-log[10](p-value))
    ) +
    theme(legend.position = "top")
}

# delta heatmap across contrasts for the top sites (by min p-value)
make_delta_heatmap <- function(dml_list, contrast_names, mod_label, top_n = TOP_N_HEATMAP) {
  df_all <- rbindlist(lapply(seq_along(dml_list), function(i) {
    dt <- as.data.table(dml_list[[i]])
    dt[, `:=`(site_id = paste(chr, pos, sep = ":"), contrast = contrast_names[i])]
    dt
  }))

  sig <- df_all[!is.na(fdr) & fdr < DML_FDR]
  if (nrow(sig) == 0) return(invisible(NULL))

  pmin_tab <- sig[, .(pmin = min(pval, na.rm = TRUE)), by = site_id]
  setorder(pmin_tab, pmin)
  top_sites <- pmin_tab$site_id[seq_len(min(top_n, nrow(pmin_tab)))]

  sub <- df_all[site_id %in% top_sites]
  delta_mat <- matrix(NA_real_, nrow = length(top_sites), ncol = length(contrast_names),
                      dimnames = list(top_sites, contrast_names))
  delta_mat[cbind(match(sub$site_id, top_sites), match(sub$contrast, contrast_names))] <- sub$diff

  max_abs <- max(abs(delta_mat), na.rm = TRUE)
  breaks  <- seq(-max_abs, max_abs, length.out = 101)
  colours <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)

  pheatmap(
    delta_mat,
    color            = colours,
    breaks           = breaks,
    cluster_rows     = TRUE,
    cluster_cols     = FALSE,
    show_rownames    = nrow(delta_mat) <= 50,
    fontsize_row     = 6,
    fontsize_col     = 9,
    na_col           = "grey90",
    main             = sprintf("%s — top %d significant sites\n\u0394 modification rate", mod_label, nrow(delta_mat)),
    silent           = TRUE
  )
}

make_sig_barplot <- function(sig_counts_df) {
  df_long <- tidyr::pivot_longer(sig_counts_df,
                                  cols      = c("n_dml_sig", "n_dmr_sig"),
                                  names_to  = "level",
                                  values_to = "n_sig")
  df_long$level <- ifelse(df_long$level == "n_dml_sig", "DML (per site)", "DMR (per transcript)")

  ggplot(df_long, aes(x = contrast, y = n_sig, fill = mod_label)) +
    geom_col(position = "dodge") +
    facet_wrap(~ level, scales = "free_y", ncol = 1) +
    scale_fill_brewer(palette = "Set2", name = "Modification") +
    labs(
      title = sprintf("Significant sites/transcripts (FDR < %.2f)", DML_FDR),
      x     = NULL,
      y     = "Count"
    ) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 9))
}


all_samples_flat <- unlist(SAMPLES)
sig_counts_list  <- list()

for (modtype in names(MOD_TYPES)) {
  mod_label <- MOD_TYPES[[modtype]]

  master <- load_mod_files(modtype, all_samples_flat)
  mats   <- get_matrices(master)
  M_all   <- mats$M
  Cov_all <- mats$Cov

  # filtering is per contrast, so the BSseq object is built inside the loop
  dml_results_for_heatmap <- list()
  contrast_names_done     <- character(0)

  for (ct in CONTRASTS) {
    cname   <- ct$name
    g1_samp <- SAMPLES[[ct$group1]]
    g2_samp <- SAMPLES[[ct$group2]]

    keep <- filter_sites(M_all, Cov_all, g1_samp, g2_samp)
    if (sum(keep) < 10) next  # too few sites to test

    M_filt   <- M_all[keep, , drop = FALSE]
    Cov_filt <- Cov_all[keep, , drop = FALSE]
    chr_vec  <- master$chr[keep]
    pos_vec  <- master$pos[keep]

    # only the 6 samples of the two groups
    both_samp <- c(g1_samp, g2_samp)
    both_cols_M   <- colnames(M_filt)   %in% paste0(both_samp, "_X")
    both_cols_Cov <- colnames(Cov_filt) %in% paste0(both_samp, "_N")

    bs_ct <- build_bsseq(
      M_filt[,   both_cols_M,   drop = FALSE],
      Cov_filt[, both_cols_Cov, drop = FALSE],
      chr_vec, pos_vec
    )

    dml_res <- DMLtest(bs_ct,
                       group1    = g1_samp,
                       group2    = g2_samp,
                       smoothing = SMOOTHING,
                       ncores    = N_CORES)

    n_sig_dml <- sum(!is.na(dml_res$fdr) & dml_res$fdr < DML_FDR)
    save_csv(dml_res, file.path(DIR_OUT, mod_label, sprintf("dml_%s.csv", cname)))

    dmr_res <- run_dmr(dml_res)
    n_sig_dmr <- if (is.null(dmr_res)) 0L else nrow(dmr_res)

    if (!is.null(dmr_res) && nrow(dmr_res) > 0) {
      save_csv(dmr_res, file.path(DIR_OUT, mod_label, sprintf("dmr_%s.csv", cname)))
    }

    p_vol <- make_volcano(dml_res, cname, mod_label)
    save_fig(p_vol, file.path(DIR_OUT, mod_label, sprintf("volcano_%s", cname)),
             width = 10, height = 8)

    dml_results_for_heatmap[[cname]] <- dml_res
    contrast_names_done <- c(contrast_names_done, cname)

    sig_counts_list[[paste(mod_label, cname, sep = "||")]] <- data.frame(
      mod_label = mod_label,
      contrast  = cname,
      n_dml_sig = n_sig_dml,
      n_dmr_sig = n_sig_dmr
    )
  }

  if (length(dml_results_for_heatmap) >= 2) {
    heat_path <- file.path(DIR_OUT, mod_label, sprintf("heatmap_%s", mod_label))
    dir.create(dirname(heat_path), recursive = TRUE, showWarnings = FALSE)

    ph <- make_delta_heatmap(dml_results_for_heatmap, contrast_names_done, mod_label)
    if (!is.null(ph)) {
      png(paste0(heat_path, ".png"), width = FIG_WIDTH * 100, height = FIG_HEIGHT * 100, res = 150)
      print(ph)
      dev.off()
      svg(paste0(heat_path, ".svg"), width = FIG_WIDTH, height = FIG_HEIGHT)
      print(ph)
      dev.off()
    }
  }
}


if (length(sig_counts_list) > 0) {
  sig_counts_df <- do.call(rbind, sig_counts_list)
  rownames(sig_counts_df) <- NULL

  save_csv(sig_counts_df, file.path(DIR_OUT, "summary", "sig_counts_summary.csv"))

  p_bar <- make_sig_barplot(sig_counts_df)
  save_fig(p_bar, file.path(DIR_OUT, "summary", "sig_counts_barplot"),
           width = 12, height = 8)
}
