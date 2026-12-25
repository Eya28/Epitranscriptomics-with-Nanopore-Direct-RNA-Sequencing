# Shared-site heatmaps of absolute m6A rates (RNA004 direct-RNA, DSS).
# Rows = sites significant (FDR<0.05) in >=1 contrast of the arm (union rule);
# cells = pooled sum(X)/sum(N) over the 3 reps of each condition.
# Genetic arm: S01, S02/c2, S04 c1/c2. Chemical arm: T1, T2, T3.

library(data.table)
library(pheatmap)
library(RColorBrewer)

dir_in  <- "/path/to/output/dss_input"
dir_dml <- "/path/to/output/data_analysis_R/dss_test_output"
dir_out <- "/path/to/output/data_analysis_R/dss_test_output"

file_pattern <- "{sample}_dss_{modtype}.txt"   # space-separated, no header, 4 cols

dml_sub <- c(m6A = "m6a/dml_m6A")
dml_tag <- c(m6A = "m6A")

samples <- list(
  S01         = c("S01_R4", "S01_R5", "S01_R7"),
  S02  = c("S02_R5", "S02_R6", "S02_R7"),
  S03  = c("S03_R5", "S03_R6", "S03_R7"),
  S04 = c("S04_R5", "S04_R6", "S04_R7"),
  S05 = c("S05_R4", "S05_R5", "S05_R7"),
  T1       = c("T1_R7", "T1_R4", "T1_R5"),
  T2       = c("T2_R4", "T2_R5", "T2_R7"),
  T3    = c("T3_R5", "T3_R4", "T3_R7"))

mods <- c(a = "m6A")

arms <- list(
  genetic = list(
    conditions = c("S01", "S02", "S03", "S04", "S05"),
    contrasts  = c("S02_vs_WT", "S03_vs_WT",
                   "S04_vs_WT", "S05_vs_WT"),
    col_labels = c(S01="S01", S02="S02", S03="S03",
                   S04="S04 c1", S05="S04 c2"),
    col_group  = c(S01="S01", S02="S02", S03="S02",
                   S04="S04", S05="S04")),
  chemical = list(
    conditions = c("T1", "T2", "T3"),
    contrasts  = c("T2_vs_T1", "T3_vs_T1"),
    col_labels = c(T1="T1", T2="T2", T3="T3"),
    col_group  = c(T1="T1", T2="T2", T3="T3")))

fdr_cut   <- 0.05    # significance for row selection
min_cov   <- 1       # need sum(N) >= this in every column
max_rows  <- 40      # cap rows so labels stay legible (full list in the CSV)
hclust_method <- "ward.D2"
hclust_dist   <- "euclidean"
sym_field <- 6       # gene symbol is the Nth "|"-field in the transcript ID
use_ensdb <- TRUE    # EnsDb fallback for symbols not parseable from the ID

dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)
set.seed(1)


count_path <- function(sample, modcode)
  file.path(dir_in, sub("\\{modtype\\}", modcode,
                        sub("\\{sample\\}", sample, file_pattern)))

dml_path <- function(mod, contrast)
  file.path(dir_dml, dml_sub[mod], sprintf("dml_%s_%s.csv", dml_tag[mod], contrast))

# Pooled sum(X)/sum(N) per condition. Count files are genome-wide, so filter to
# keep_sites on read -- peak memory scales with the union, not the whole genome.
condition_rates <- function(modcode, conditions, keep_sites) {
  keep_dt <- data.table(site = keep_sites, key = "site")
  per_cond <- lapply(conditions, function(cond) {
    reps <- rbindlist(lapply(samples[[cond]], function(s) {
      fp <- count_path(s, modcode)
      if (!file.exists(fp)) stop("Count file not found: ", fp)
      # force sep=" ": transcript IDs contain "|", which fread may auto-split on
      dt <- fread(fp, sep = " ", header = FALSE)
      setnames(dt, 1:4, c("chr", "pos", "N", "X"))
      dt[, site := paste(chr, pos, sep = ":")]
      dt[keep_dt, on = "site", nomatch = 0L, .(chr, pos, N, X)]
    }))
    pooled <- reps[, .(sumX = sum(X), sumN = sum(N)), by = .(chr, pos)]
    pooled[, rate := sumX / sumN][, sumX := NULL]
    setnames(pooled, c("rate", "sumN"), c(paste0(cond, "_rate"), paste0(cond, "_N")))
    setkey(pooled, chr, pos)
    pooled
  })
  Reduce(function(a, b) merge(a, b, by = c("chr", "pos"), all = TRUE), per_cond)
}

read_dml <- function(mod, contrast) {
  fp <- dml_path(mod, contrast)
  if (!file.exists(fp)) stop("DML file not found: ", fp)
  dt <- fread(fp, select = c("chr", "pos", "diff", "fdr"))
  dt[, site := paste(chr, pos, sep = ":")]
  setkey(dt, site)
  dt
}

# gene symbol from the "|"-delimited transcript ID (field sym_field), EnsDb fallback
map_symbols <- function(tx_ids) {
  out <- setNames(rep(NA_character_, length(tx_ids)), tx_ids)
  if (!is.na(sym_field)) {
    sym <- vapply(strsplit(tx_ids, "|", fixed = TRUE), function(p) {
      if (length(p) >= sym_field) {
        v <- trimws(p[sym_field])
        if (nzchar(v) && v != "-") return(v)
      }
      NA_character_
    }, character(1))
    out <- setNames(sym, tx_ids)
  }
  need <- is.na(out)
  if (any(need) && use_ensdb &&
      requireNamespace("EnsDb.Hsapiens.v86", quietly = TRUE) &&
      requireNamespace("ensembldb", quietly = TRUE)) {
    edb <- EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86
    enst <- sub("\\..*$", "", sub("\\|.*$", "", tx_ids[need]))
    res <- tryCatch(
      ensembldb::transcripts(edb, filter = ensembldb::TxIdFilter(unique(enst)),
                             columns = c("tx_id", "gene_name")),
      error = function(e) NULL)
    if (!is.null(res))
      out[need] <- unname(setNames(res$gene_name, res$tx_id)[enst])
  }
  out
}

row_label <- function(chr, pos, symbol) {
  base <- ifelse(!is.na(symbol) & nzchar(symbol), symbol, sub("\\|.*$", "", chr))
  paste(base, pos, sep = ":")
}

# pin cell size in points so cells stay square; size the PNG canvas to the gtable
save_heatmap <- function(mat, col_ann, ann_colors, title, out_stub, row_labels) {
  n <- nrow(mat)
  show_rn <- n <= 80
  fs_row  <- if (n <= 25) 9 else if (n <= 40) 8 else if (n <= 60) 7 else 6
  ph <- do.call(pheatmap, list(
    mat = mat,
    color = colorRampPalette(brewer.pal(9, "YlGnBu"))(100),
    breaks = seq(0, 1, length.out = 101),
    cluster_rows = n >= 2, cluster_cols = FALSE,
    clustering_distance_rows = hclust_dist, clustering_method = hclust_method,
    annotation_col = col_ann, annotation_colors = ann_colors,
    show_rownames = show_rn, labels_row = if (show_rn) row_labels else rep("", n),
    cellwidth = 22, cellheight = 12, fontsize_row = fs_row, fontsize_col = 9,
    angle_col = 45, na_col = "grey90", main = title, silent = TRUE))
  gt <- ph$gtable
  ti <- which(gt$layout$name == "main")
  if (length(ti) == 1)
    gt$grobs[[ti]] <- grid::textGrob(title, x = grid::unit(0.01, "npc"), hjust = 0,
                                     gp = grid::gpar(fontface = "bold", fontsize = 12))
  fw <- grid::convertWidth(sum(gt$widths), "inches", valueOnly = TRUE) + 0.3
  fh <- max(4, grid::convertHeight(sum(gt$heights), "inches", valueOnly = TRUE) + 0.3)
  png(paste0(out_stub, ".png"), width = fw * 150, height = fh * 150, res = 150)
  grid::grid.newpage(); grid::grid.draw(gt); dev.off()
  message(sprintf("  wrote %s.png  (%d rows, %.1fx%.1f in)", out_stub, n, fw, fh))
}




count_rows <- list()

for (arm_name in names(arms)) {
  arm <- arms[[arm_name]]
  conds <- arm$conditions
  message(sprintf("\n=== %s arm ===", arm_name))

  col_ann <- data.frame(group = unname(arm$col_group[conds]), row.names = conds)
  grp_lv <- unique(arm$col_group[conds])
  ann_colors <- list(group = setNames(
    brewer.pal(max(3, length(grp_lv)), "Set2")[seq_along(grp_lv)], grp_lv))

  for (modcode in names(mods)) {
    mod <- mods[[modcode]]
    message(sprintf("\n  -- %s --", mod))

    # union of significant sites across the arm's contrasts
    # (DML files are multi-GB: read one, keep sig rows, free before the next)
    sig_sets <- list(); sig_stats <- list()
    for (ct in arm$contrasts) {
      d <- read_dml(mod, ct)
      d_sig <- d[!is.na(fdr) & fdr < fdr_cut, .(site, diff, fdr)]
      setkey(d_sig, site)
      sig_sets[[ct]] <- d_sig$site
      sig_stats[[ct]] <- d_sig
      rm(d); gc(FALSE)
    }
    union_sites <- Reduce(union, sig_sets)
    n_hits <- table(unlist(sig_sets))

    if (!length(union_sites)) {
      message("     no significant sites -- skipped.")
      count_rows[[paste(arm_name, mod)]] <-
        data.frame(arm = arm_name, mod = mod, n_union = 0, n_plotted = 0)
      next
    }
    message(sprintf("     union sites: %d", length(union_sites)))

    # absolute rates from counts
    rates <- condition_rates(modcode, conds, union_sites)
    rates[, site := paste(chr, pos, sep = ":")]
    setkey(rates, site)
    sub <- rates[site %in% union_sites]

    # keep only sites covered in every column
    n_cols <- paste0(conds, "_N")
    rate_cols <- paste0(conds, "_rate")
    keep <- Reduce(`&`, lapply(n_cols, function(c) !is.na(sub[[c]]) & sub[[c]] >= min_cov)) &
            Reduce(`&`, lapply(rate_cols, function(c) !is.na(sub[[c]])))
    if (sum(!keep) > 0) message(sprintf("     dropped %d site(s) lacking coverage.", sum(!keep)))
    sub <- sub[keep]

    if (!nrow(sub)) {
      message("     no sites left after coverage filter -- skipped.")
      count_rows[[paste(arm_name, mod)]] <-
        data.frame(arm = arm_name, mod = mod, n_union = length(union_sites), n_plotted = 0)
      next
    }

    # smallest FDR across contrasts, for ranking / capping
    fdr_mat <- sapply(arm$contrasts, function(ct)
      sig_stats[[ct]][match(sub$site, sig_stats[[ct]]$site), fdr])
    if (is.null(dim(fdr_mat))) fdr_mat <- matrix(fdr_mat, nrow = nrow(sub))
    sub[, min_fdr := apply(fdr_mat, 1, function(x) suppressWarnings(min(x, na.rm = TRUE)))]

    capped <- FALSE
    if (nrow(sub) > max_rows) {
      capped <- TRUE
      ord <- order(sub$min_fdr)[seq_len(max_rows)]
      sub_plot <- sub[ord]
      message(sprintf("     %d > cap %d -> top %d by significance.", nrow(sub), max_rows, max_rows))
    } else {
      sub_plot <- sub
    }

    # heatmap
    mat <- as.matrix(sub_plot[, ..rate_cols])
    colnames(mat) <- conds; rownames(mat) <- sub_plot$site
    rlab <- row_label(sub_plot$chr, sub_plot$pos, unname(map_symbols(sub_plot$chr)))
    arm_disp <- paste0(toupper(substring(arm_name, 1, 1)), substring(arm_name, 2))
    title <- if (capped)
      sprintf("%s  -  %s arm  (top %d of %d sites)", mod, arm_disp, nrow(sub_plot), nrow(sub))
    else
      sprintf("%s  -  %s arm  (%d sites)", mod, arm_disp, nrow(sub_plot))
    save_heatmap(mat, col_ann, ann_colors, title,
                 file.path(dir_out, sprintf("heatmap_%s_%s", arm_name, mod)), rlab)

    # companion table (all kept sites, not just plotted)
    comp <- data.table(transcript = sub$chr, pos = sub$pos,
                       symbol = unname(map_symbols(sub$chr)),
                       n_sig_contrasts = as.integer(n_hits[sub$site]),
                       min_fdr = sub$min_fdr)
    for (c in rate_cols) comp[[c]] <- sub[[c]]
    for (ct in arm$contrasts) {
      idx <- match(sub$site, sig_stats[[ct]]$site)
      comp[[paste0("fdr_",  ct)]] <- sig_stats[[ct]][idx, fdr]
      comp[[paste0("diff_", ct)]] <- sig_stats[[ct]][idx, diff]
    }
    fwrite(comp, file.path(dir_out, sprintf("%s_%s_sites.csv", arm_name, mod)))
    message(sprintf("     wrote %s_%s_sites.csv  (%d sites)", arm_name, mod, nrow(comp)))

    count_rows[[paste(arm_name, mod)]] <-
      data.frame(arm = arm_name, mod = mod, n_union = length(union_sites),
                 n_plotted = nrow(sub_plot), capped = capped)
  }
}

if (length(count_rows)) {
  cnt <- rbindlist(lapply(count_rows, as.data.table), fill = TRUE)
  fwrite(cnt, file.path(dir_out, "shared_site_counts.csv"))
  message("\n=== row counts ==="); print(cnt)
}
message(sprintf("\nDone. Outputs in: %s", normalizePath(dir_out, mustWork = FALSE)))
