#!/usr/bin/env Rscript
# Integrate m6A differential methylation (DSS) with DGE (DESeq2) -- 4-color scatter.

library(data.table)
library(ggplot2)
library(dplyr)

base <- "/path/to/output/data_analysis_R"
dml_root   <- file.path(base, "dss_test_output/m6a/dml_m6A")
dmr_root   <- file.path(base, "dss_test_output/m6a/dmr_m6a")
deseq_wt   <- file.path(base, "deseq2/deseq2_results")
deseq_treat <- file.path(base, "deseq2/deseq2_results_T2_T3")
out_dir    <- file.path(base, "integrative_analysis")

contrasts <- list(
  S02  = list(meth = "dml_m6A_S02_vs_WT",  dmr = "dmr_m6A_S02_vs_WT",
                    tag = "S02_vs_WT",   root = deseq_wt,   g1 = "S02",   g2 = "S01"),
  S03  = list(meth = "dml_m6A_S03_vs_WT",  dmr = "dmr_m6A_S03_vs_WT",
                    tag = "S03_vs_WT",   root = deseq_wt,   g1 = "S03",   g2 = "S01"),
  S04 = list(meth = "dml_m6A_S04_vs_WT", dmr = "dmr_m6A_S04_vs_WT",
                    tag = "S04_vs_WT",  root = deseq_wt,   g1 = "S04",  g2 = "S01"),
  S05 = list(meth = "dml_m6A_S05_vs_WT", dmr = "dmr_m6A_S05_vs_WT",
                    tag = "S05_vs_WT",  root = deseq_wt,   g1 = "S05",  g2 = "S01"),
  T2      = list(meth = "dml_m6A_T2_vs_T1",      dmr = "dmr_m6A_T2_vs_T1",
                    tag = "T2_vs_T1",   root = deseq_treat, g1 = "T2",     g2 = "T1"),
  T3    = list(meth = "dml_m6A_T3_vs_T1",  dmr = "dmr_m6A_T3_vs_T1",
                    tag = "T3_vs_T1", root = deseq_treat, g1 = "T3", g2 = "T1"))

deseq_id_col      <- "feature"
deseq_lfc_col     <- "log2FC_shrunk"
deseq_padj_col    <- "padj"
deseq_biotype_col <- "biotype"

de_thresholds <- c(0.58, 1.0)
padj_cut   <- 0.05
dml_fdr    <- 0.05
do_dml     <- TRUE
do_dmr     <- TRUE
dmr_gene_agg <- "max"
save_svg   <- FALSE
dpi        <- 150

# ---- helpers ----

# case-insensitive dir/file resolution (folders are sometimes m6a, sometimes m6A)
resolve_dir <- function(dir) {
  if (dir.exists(dir)) return(dir)
  parent <- dirname(dir); leaf <- basename(dir)
  if (dir.exists(parent)) {
    hit <- list.dirs(parent, full.names = FALSE, recursive = FALSE)
    hit <- hit[tolower(hit) == tolower(leaf)]
    if (length(hit)) return(file.path(parent, hit[1]))
  }
  dir
}

resolve_path <- function(dir, stem) {
  dir <- resolve_dir(dir)
  cand <- c(file.path(dir, stem), file.path(dir, paste0(stem, ".csv")),
            file.path(dir, paste0(stem, ".txt")))
  hit <- cand[file.exists(cand)]
  if (!length(hit) && dir.exists(dir)) {
    files <- list.files(dir, full.names = FALSE)
    want <- tolower(c(stem, paste0(stem, ".csv"), paste0(stem, ".txt")))
    m <- files[tolower(files) %in% want]
    if (length(m)) hit <- file.path(dir, m[1])
  }
  if (!length(hit)) stop("File not found: ", paste(cand, collapse = "\n  "))
  hit[1]
}

# parse GENCODE compound id: ENST..|ENSG..|OTT..|OTT..|name|GENE|len|biotype
parse_compound_id <- function(ids) {
  ids <- as.character(ids)
  parts <- strsplit(ids, "|", fixed = TRUE)
  pick <- function(v, pattern) {
    m <- grep(pattern, v, value = TRUE)
    if (length(m)) sub("\\..*$", "", m[1]) else NA_character_
  }
  pick_biotype <- function(v) {
    cand <- v[grepl("^[A-Za-z][A-Za-z_]+$", v) & !grepl("^(ENST|ENSG|OTT)", v)]
    if (!length(cand)) return(NA_character_)
    known <- grep("protein_coding|lncRNA|miRNA|snRNA|snoRNA|misc_RNA|pseudogene|nonsense_mediated|retained_intron|processed_transcript|antisense|TEC|rRNA|Mt_", cand, value = TRUE)
    if (length(known)) known[length(known)] else cand[length(cand)]
  }
  enst <- vapply(parts, pick, "", pattern = "ENST")
  ensg <- vapply(parts, pick, "", pattern = "ENSG")
  biotype <- vapply(parts, pick_biotype, "")
  bare <- sub("\\..*$", "", ids)
  enst[is.na(enst) & grepl("^ENST", bare)] <- bare[is.na(enst) & grepl("^ENST", bare)]
  ensg[is.na(ensg) & grepl("^ENSG", bare)] <- bare[is.na(ensg) & grepl("^ENSG", bare)]
  data.frame(enst = enst, ensg = ensg, biotype = biotype, stringsAsFactors = FALSE)
}

normalise_deseq_id <- function(ids, level) {
  p <- parse_compound_id(ids)
  out <- if (level == "transcript") p$enst else p$ensg
  raw <- sub("\\..*$", "", as.character(ids))
  out[is.na(out)] <- raw[is.na(out)]
  out
}

# ---- loaders ----

load_dml <- function(path) {
  d <- fread(path, showProgress = FALSE, data.table = FALSE)
  for (col in c("chr", "diff", "fdr"))
    if (!col %in% names(d)) stop("DML missing column: ", col)
  ids <- parse_compound_id(d$chr)
  data.frame(enst = ids$enst, ensg = ids$ensg, biotype = ids$biotype,
             meth_diff = as.numeric(d$diff), meth_fdr = as.numeric(d$fdr),
             stringsAsFactors = FALSE)
}

load_dmr <- function(path) {
  d <- fread(path, showProgress = FALSE, data.table = FALSE)
  for (col in c("chr", "diff.Methy"))
    if (!col %in% names(d)) stop("DMR missing column: ", col)
  ids <- parse_compound_id(d$chr)
  data.frame(enst = ids$enst, ensg = ids$ensg, biotype = ids$biotype,
             meth_diff = as.numeric(d$`diff.Methy`), stringsAsFactors = FALSE)
}

load_deseq <- function(root, tag, level) {
  f <- file.path(root, "tables", sprintf("genotype_%s_%s_DESeq2.csv", level, tag))
  if (!file.exists(f)) stop("DESeq2 file not found: ", f)
  d <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  for (col in c(deseq_id_col, deseq_lfc_col, deseq_padj_col))
    if (!col %in% names(d)) stop("DESeq2 missing column: ", col)
  data.frame(
    join_id = normalise_deseq_id(d[[deseq_id_col]], level),
    gene_log2fc = as.numeric(d[[deseq_lfc_col]]),
    gene_padj = as.numeric(d[[deseq_padj_col]]),
    deseq_biotype = if (deseq_biotype_col %in% names(d)) as.character(d[[deseq_biotype_col]]) else NA,
    stringsAsFactors = FALSE)
}

# ---- merge + classify ----

collapse_meth <- function(meth, level, is_dml) {
  key <- if (level == "transcript") "enst" else "ensg"
  meth <- meth[!is.na(meth[[key]]), , drop = FALSE]
  if (!nrow(meth)) return(meth[0, ])
  meth$.k <- meth[[key]]

  if (is_dml) {
    agg <- meth %>% group_by(.k) %>% summarise(
      enst = first(enst), ensg = first(ensg),
      biotype = first(na.omit(biotype)),
      meth_diff = meth_diff[which.max(abs(meth_diff))],
      meth_fdr = suppressWarnings(min(meth_fdr, na.rm = TRUE)), .groups = "drop")
  } else if (dmr_gene_agg == "mean" && level == "gene") {
    agg <- meth %>% group_by(.k) %>% summarise(
      enst = first(enst), ensg = first(ensg),
      biotype = first(na.omit(biotype)),
      meth_diff = mean(meth_diff, na.rm = TRUE), .groups = "drop")
  } else {
    agg <- meth %>% group_by(.k) %>% summarise(
      enst = first(enst), ensg = first(ensg),
      biotype = first(na.omit(biotype)),
      meth_diff = meth_diff[which.max(abs(meth_diff))], .groups = "drop")
  }
  agg$join_id <- agg$.k
  agg$.k <- NULL
  as.data.frame(agg)
}

merge_and_classify <- function(meth_collapsed, deseq, level, is_dml, de_thr) {
  merged <- merge(meth_collapsed, deseq, by = "join_id", all.x = TRUE)
  if (!sum(!is.na(merged$gene_log2fc))) stop("Merge produced zero paired features")

  merged$gene_biotype <- ifelse(is.na(merged$biotype) | merged$biotype == "",
                                merged$deseq_biotype, merged$biotype)
  merged$meth_sig <- if (is_dml) !is.na(merged$meth_fdr) & merged$meth_fdr < dml_fdr else TRUE
  merged$dge_sig <- !is.na(merged$gene_log2fc) & !is.na(merged$gene_padj) &
    abs(merged$gene_log2fc) > de_thr & merged$gene_padj < padj_cut
  merged$point_color <- case_when(
    merged$dge_sig & merged$meth_sig  ~ "purple",
    merged$dge_sig & !merged$meth_sig ~ "red",
    !merged$dge_sig & merged$meth_sig ~ "blue",
    TRUE                              ~ "black")
  merged
}

# ---- plot ----

build_plot <- function(merged, tag, level_label, de_thr, g1, g2) {
  m <- merged[is.finite(merged$meth_diff) & is.finite(merged$gene_log2fc), ]
  key <- m[m$meth_sig & m$dge_sig, ]
  n_hyper_up   <- sum(key$meth_diff > 0 & key$gene_log2fc > 0)
  n_hyper_down <- sum(key$meth_diff > 0 & key$gene_log2fc < 0)
  n_hypo_up    <- sum(key$meth_diff < 0 & key$gene_log2fc > 0)
  n_hypo_down  <- sum(key$meth_diff < 0 & key$gene_log2fc < 0)

  xr <- range(m$meth_diff, na.rm = TRUE)
  yr <- range(m$gene_log2fc, na.rm = TRUE)
  lab <- data.frame(
    x = c(xr[1], xr[2], xr[1], xr[2]),
    y = c(yr[2], yr[2], yr[1], yr[1]),
    hjust = c(0, 1, 0, 1), vjust = c(1, 1, 0, 0),
    label = c(sprintf("Hypo-Up: %d", n_hypo_up),
              sprintf("Hyper-Up: %d", n_hyper_up),
              sprintf("Hypo-Down: %d", n_hypo_down),
              sprintf("Hyper-Down: %d", n_hyper_down)))

  col_levels <- c("purple", "red", "blue", "black")
  col_labels <- c("DGE + m6A Significant", "DGE Significant",
                  "m6A Significant", "Not Significant")
  m$sig_cat <- factor(m$point_color, levels = col_levels)

  p <- ggplot(m, aes(meth_diff, gene_log2fc)) +
    geom_point(aes(color = sig_cat), alpha = 0.7) +
    scale_color_manual(values = setNames(col_levels, col_levels),
                       labels = col_labels, breaks = col_levels, drop = FALSE,
                       na.translate = FALSE) +
    geom_vline(xintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.5) +
    geom_hline(yintercept = c(-de_thr, de_thr), color = "gray", linetype = "dashed", linewidth = 0.5) +
    geom_text(data = lab, aes(x, y, label = label, hjust = hjust, vjust = vjust),
              inherit.aes = FALSE, size = 3.2, fontface = "bold") +
    theme_minimal() +
    theme(text = element_text(family = "Liberation Sans")) +
    labs(title = sprintf("m6A (%s vs %s) vs Expression  [%s, DGE|log2FC|>%.2f]",
                         g1, g2, level_label, de_thr),
         x = sprintf("Delta m6A (%s - %s)  [%s]", g1, g2, level_label),
         y = sprintf("Log2FC (%s)", deseq_lfc_col), color = "Significance")

  list(plot = p,
       counts = c(hyper_up = n_hyper_up, hyper_down = n_hyper_down,
                  hypo_up = n_hypo_up, hypo_down = n_hypo_down))
}

summarize_clusters <- function(merged, g1, g2) {
  d <- merged
  d$gene_biotype[is.na(d$gene_biotype) | d$gene_biotype == ""] <- "unknown"

  groups <- list(
    sig_up_hyper   = d$dge_sig & d$meth_sig & d$gene_log2fc > 0 & d$meth_diff > 0,
    sig_up_hypo    = d$dge_sig & d$meth_sig & d$gene_log2fc > 0 & d$meth_diff < 0,
    sig_down_hypo  = d$dge_sig & d$meth_sig & d$gene_log2fc < 0 & d$meth_diff < 0,
    sig_down_hyper = d$dge_sig & d$meth_sig & d$gene_log2fc < 0 & d$meth_diff > 0,
    noDGE_hyper    = !d$dge_sig & d$meth_sig & d$meth_diff > 0,
    noDGE_hypo     = !d$dge_sig & d$meth_sig & d$meth_diff < 0)

  out <- lapply(names(groups), function(nm) {
    sub <- d[groups[[nm]], ]
    if (!nrow(sub)) return(NULL)
    as.data.frame(sub) %>%
      group_by(gene_biotype) %>%
      summarise(count = n(), .groups = "drop") %>%
      mutate(frequency = count / sum(count), group = nm, group1 = g1, group2 = g2)
  })
  out <- Filter(Negate(is.null), out)
  if (length(out)) bind_rows(out) else
    data.frame(gene_biotype = character(), count = integer(),
               frequency = numeric(), group = character(),
               group1 = character(), group2 = character())
}

save_fig <- function(p, stem, w = 7, h = 6) {
  ggsave(paste0(stem, ".png"), p, width = w, height = h, dpi = dpi)
  if (save_svg) ggsave(paste0(stem, ".svg"), p, width = w, height = h)
}

# ---- driver ----

dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "tables"),  recursive = TRUE, showWarnings = FALSE)

thr_tag <- function(thr) sub("\\.", "", sprintf("%.2f", thr))

run_levels <- function(tag, info, meth_collapsed, level, is_dml) {
  method_label <- if (is_dml) "DML" else "DMR"
  level_label  <- sprintf("%s / %s", method_label, level)
  deseq <- load_deseq(info$root, info$tag, level)

  for (thr in de_thresholds) {
    merged <- merge_and_classify(meth_collapsed, deseq, level, is_dml, thr)
    q <- build_plot(merged, tag, level_label, thr, info$g1, info$g2)
    clusters <- summarize_clusters(merged, info$g1, info$g2)

    lvl_short <- if (is_dml) "DML" else "DMR"
    lvlkey    <- if (level == "gene") "gene" else "tx"
    stem <- file.path(out_dir, "figures",
                      sprintf("m6a_dge_%s_%s_%s_thr%s", tag, lvl_short, lvlkey, thr_tag(thr)))
    save_fig(q$plot, stem)

    write.csv(merged,
              file.path(out_dir, "tables",
                        sprintf("m6a_dge_merged_%s_%s_%s_thr%s.csv", tag, lvl_short, lvlkey, thr_tag(thr))),
              row.names = FALSE)
    write.csv(clusters,
              file.path(out_dir, "tables",
                        sprintf("m6a_dge_clusters_%s_%s_%s_thr%s.csv", tag, lvl_short, lvlkey, thr_tag(thr))),
              row.names = FALSE)
  }
}

run_contrast <- function(tag) {
  info <- contrasts[[tag]]

  if (do_dmr) {
    dmr <- load_dmr(resolve_path(dmr_root, info$dmr))
    run_levels(tag, info, collapse_meth(dmr, "transcript", is_dml = FALSE), "transcript", is_dml = FALSE)
    run_levels(tag, info, collapse_meth(dmr, "gene",       is_dml = FALSE), "gene",       is_dml = FALSE)
    rm(dmr); gc(FALSE)
  }

  if (do_dml) {
    dml <- load_dml(resolve_path(dml_root, info$meth))
    run_levels(tag, info, collapse_meth(dml, "transcript", is_dml = TRUE), "transcript", is_dml = TRUE)
    run_levels(tag, info, collapse_meth(dml, "gene",       is_dml = TRUE), "gene",       is_dml = TRUE)
    rm(dml); gc(FALSE)
  }
}

for (tag in names(contrasts))
  tryCatch(run_contrast(tag), error = function(e) NULL)
