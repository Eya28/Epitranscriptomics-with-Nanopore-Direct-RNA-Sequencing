#!/usr/bin/env Rscript
# GSEA + ORA on DESeq2 gene-level results (m6A, 6 contrasts).

library(clusterProfiler)
library(org.Hs.eg.db)
library(ReactomePA)
library(msigdbr)
library(enrichplot)
library(ggplot2)
library(dplyr)

base_dir <- "/path/to/output/data_analysis_R"
deseq_wt   <- file.path(base_dir, "deseq2", "deseq2_results")
deseq_treat <- file.path(base_dir, "deseq2", "deseq2_results_T2_T3")
out_dir    <- file.path(base_dir, "enrichment_analysis")

# DESeq2 CSVs: <root>/tables/genotype_gene_<tag>_DESeq2.csv
col_id     <- "feature"
col_symbol <- "symbol"
col_lfc    <- "log2FC_shrunk"
col_pval   <- "pvalue"
col_padj   <- "padj"

contrasts <- list(
  S02  = list(tag = "S02_vs_WT",     root = deseq_wt),
  S03  = list(tag = "S03_vs_WT",     root = deseq_wt),
  S04 = list(tag = "S04_vs_WT",    root = deseq_wt),
  S05 = list(tag = "S05_vs_WT",    root = deseq_wt),
  T2      = list(tag = "T2_vs_T1",     root = deseq_treat),
  T3    = list(tag = "T3_vs_T1", root = deseq_treat))

lfc_thresholds <- c(0.58, 1.0)
padj_cut   <- 0.05
qval_cut   <- 0.05
go_ont     <- "BP"
kegg_org   <- "hsa"
org_db     <- org.Hs.eg.db
top_n      <- 20
top_n_curve <- 5
min_gs     <- 10
max_gs     <- 500
dpi        <- 150

set.seed(1234)
theme_set(theme_bw(base_size = 11) +
          theme(text = element_text(family = "Liberation Sans")))

# ---- helpers ----

get_hallmark <- function() {
  h <- msigdbr(species = "Homo sapiens", category = "H")
  gene_col <- if ("ncbi_gene" %in% names(h)) "ncbi_gene" else "entrez_gene"
  unique(na.omit(data.frame(term = h$gs_name, gene = as.character(h[[gene_col]]),
                            stringsAsFactors = FALSE)))
}

load_deseq <- function(root, tag) {
  f <- file.path(root, "tables", sprintf("genotype_gene_%s_DESeq2.csv", tag))
  if (!file.exists(f)) stop("DESeq2 file not found: ", f)
  d <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  need <- c(col_id, col_lfc, col_pval, col_padj)
  if (!all(need %in% names(d))) stop("Missing columns in ", basename(f))
  d$ensg   <- sub("\\..*$", "", as.character(d[[col_id]]))
  d$symbol <- if (col_symbol %in% names(d)) as.character(d[[col_symbol]]) else NA
  d$lfc    <- suppressWarnings(as.numeric(d[[col_lfc]]))
  d$pval   <- suppressWarnings(as.numeric(d[[col_pval]]))
  d$padj   <- suppressWarnings(as.numeric(d[[col_padj]]))
  d
}

# ENSG -> Entrez, SYMBOL fallback for unmapped
map_entrez <- function(df) {
  m1 <- suppressMessages(AnnotationDbi::select(org_db, keys = unique(df$ensg),
          keytype = "ENSEMBL", columns = "ENTREZID"))
  m1 <- m1[!is.na(m1$ENTREZID) & !duplicated(m1$ENSEMBL), ]
  df$entrez <- m1$ENTREZID[match(df$ensg, m1$ENSEMBL)]

  need <- is.na(df$entrez) & !is.na(df$symbol) & df$symbol != ""
  if (any(need)) {
    m2 <- suppressMessages(AnnotationDbi::select(org_db, keys = unique(df$symbol[need]),
            keytype = "SYMBOL", columns = "ENTREZID"))
    m2 <- m2[!is.na(m2$ENTREZID) & !duplicated(m2$SYMBOL), ]
    df$entrez[need] <- m2$ENTREZID[match(df$symbol[need], m2$SYMBOL)]
  }
  df
}

# ranking metric: sign(lfc) * -log10(p); collapse duplicated entrez keeping most extreme
build_ranked <- function(df) {
  d <- df[!is.na(df$entrez) & !is.na(df$lfc) & !is.na(df$pval), ]
  p <- d$pval; p[p <= 0] <- .Machine$double.xmin
  metric <- sign(d$lfc) * -log10(p)
  o <- order(abs(metric), decreasing = TRUE)
  d <- d[o, ]; metric <- metric[o]
  keep <- !duplicated(d$entrez)
  v <- metric[keep]; names(v) <- d$entrez[keep]
  sort(v, decreasing = TRUE)
}

deg_lists <- function(df, thr) {
  sig <- !is.na(df$padj) & df$padj < padj_cut & !is.na(df$lfc) & abs(df$lfc) > thr
  list(
    up   = unique(df$entrez[sig & df$lfc > 0 & !is.na(df$entrez)]),
    down = unique(df$entrez[sig & df$lfc < 0 & !is.na(df$entrez)]))
}

thr_tag <- function(thr) sub("\\.", "", sprintf("%.2f", thr))

write_res <- function(obj, path) {
  df <- tryCatch(as.data.frame(obj), error = function(e) NULL)
  if (is.null(df) || !nrow(df)) return(invisible())
  write.csv(df, path, row.names = FALSE)
}

save_png <- function(p, stem, w = 8, h = 6)
  ggsave(paste0(stem, ".png"), p, width = w, height = h, dpi = dpi, bg = "white")

# ---- enrichment ----

run_gsea <- function(ranked, hallmark) {
  list(
    GOBP = tryCatch(gseGO(ranked, OrgDb = org_db, ont = go_ont, keyType = "ENTREZID",
              minGSSize = min_gs, maxGSSize = max_gs, pvalueCutoff = qval_cut,
              eps = 0, seed = TRUE, verbose = FALSE), error = function(e) NULL),
    KEGG = tryCatch(gseKEGG(ranked, organism = kegg_org, minGSSize = min_gs, maxGSSize = max_gs,
              pvalueCutoff = qval_cut, eps = 0, seed = TRUE, verbose = FALSE), error = function(e) NULL),
    Reactome = tryCatch(gsePathway(ranked, organism = "human", minGSSize = min_gs, maxGSSize = max_gs,
              pvalueCutoff = qval_cut, eps = 0, seed = TRUE, verbose = FALSE), error = function(e) NULL),
    Hallmark = tryCatch(GSEA(ranked, TERM2GENE = hallmark, minGSSize = min_gs, maxGSSize = max_gs,
              pvalueCutoff = qval_cut, eps = 0, seed = TRUE, verbose = FALSE), error = function(e) NULL))
}

run_ora <- function(genes, universe, hallmark) {
  if (!length(genes)) return(list(GOBP=NULL, KEGG=NULL, Reactome=NULL, Hallmark=NULL))
  list(
    GOBP = tryCatch(enrichGO(genes, OrgDb = org_db, ont = go_ont, keyType = "ENTREZID",
              universe = universe, pvalueCutoff = qval_cut, qvalueCutoff = qval_cut,
              minGSSize = min_gs, maxGSSize = max_gs), error = function(e) NULL),
    KEGG = tryCatch(enrichKEGG(genes, organism = kegg_org, universe = universe,
              pvalueCutoff = qval_cut, minGSSize = min_gs, maxGSSize = max_gs), error = function(e) NULL),
    Reactome = tryCatch(enrichPathway(genes, organism = "human", universe = universe,
              pvalueCutoff = qval_cut, qvalueCutoff = qval_cut,
              minGSSize = min_gs, maxGSSize = max_gs), error = function(e) NULL),
    Hallmark = tryCatch(enricher(genes, TERM2GENE = hallmark, universe = universe,
              pvalueCutoff = qval_cut, qvalueCutoff = qval_cut,
              minGSSize = min_gs, maxGSSize = max_gs), error = function(e) NULL))
}

# ---- plots ----

wrap_axis <- function(width = 40)
  scale_y_discrete(labels = function(x)
    vapply(x, function(s) paste(strwrap(s, width = width), collapse = "\n"), character(1)))

dot_height <- function(n) max(5, 0.55 * n + 2)

plot_gsea_dot <- function(g, title, stem) {
  if (is.null(g) || nrow(as.data.frame(g)) == 0) return(invisible())
  df <- as.data.frame(g)
  n  <- min(top_n, nrow(df))
  n_side <- suppressWarnings(max(table(sign(df$NES)[order(-abs(df$NES))][seq_len(n)])))
  if (!is.finite(n_side) || n_side < 1) n_side <- n
  p <- tryCatch(dotplot(g, showCategory = n, split = ".sign") +
                  facet_grid(. ~ .sign) + ggtitle(title),
                error = function(e) dotplot(g, showCategory = n) + ggtitle(title))
  p <- p + wrap_axis(40) +
    theme(axis.text.y = element_text(size = 7, lineheight = 0.85),
          plot.margin = margin(6, 10, 6, 6))
  save_png(p, stem, w = 11, h = dot_height(n_side))
}

plot_gsea_curves <- function(g, title, stem) {
  df <- as.data.frame(g)
  if (is.null(g) || nrow(df) == 0) return(invisible())
  ids <- df$ID[order(df$p.adjust)][seq_len(min(top_n_curve, nrow(df)))]
  p <- tryCatch(gseaplot2(g, geneSetID = ids, title = title, pvalue_table = FALSE),
                error = function(e) NULL)
  if (!is.null(p))
    ggsave(paste0(stem, ".png"), p, width = 9, height = 6, dpi = dpi, bg = "white")
}

plot_nes_bar <- function(g, title, stem) {
  df <- as.data.frame(g)
  if (is.null(g) || nrow(df) == 0) return(invisible())
  df <- df[order(df$NES), ]
  top <- unique(rbind(head(df, 10), tail(df, 10)))
  top$Description <- factor(top$Description, levels = top$Description[order(top$NES)])
  p <- ggplot(top, aes(NES, Description, fill = NES > 0)) +
    geom_col() +
    scale_fill_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "#2471A3"),
                      labels = c(`TRUE` = "Up (NES>0)", `FALSE` = "Down (NES<0)"), name = NULL) +
    labs(title = title, x = "NES", y = NULL)
  save_png(p, stem, w = 9, h = 7)
}

plot_ora_dot <- function(o, title, stem) {
  if (is.null(o) || nrow(as.data.frame(o)) == 0) return(invisible())
  n <- min(top_n, nrow(as.data.frame(o)))
  p <- dotplot(o, showCategory = n) + ggtitle(title) + wrap_axis(40) +
    theme(axis.text.y = element_text(size = 7, lineheight = 0.85),
          plot.margin = margin(6, 10, 6, 6))
  save_png(p, stem, w = 9, h = dot_height(n))
}

# ---- driver ----

dir.create(file.path(out_dir, "tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)

hallmark_t2g <- get_hallmark()

collections <- c("GOBP", "KEGG", "Reactome", "Hallmark")
summary_store <- list()

run_contrast <- function(tag) {
  info <- contrasts[[tag]]
  df <- load_deseq(info$root, info$tag)
  df <- map_entrez(df)
  universe <- unique(df$entrez[!is.na(df$entrez) & !is.na(df$padj)])

  ranked <- build_ranked(df)
  gsea <- run_gsea(ranked, hallmark_t2g)
  for (cc in collections) {
    g <- gsea[[cc]]
    write_res(g, file.path(out_dir, "tables", sprintf("gsea_%s_%s.csv", tag, cc)))
    stem <- file.path(out_dir, "figures", sprintf("gsea_%s_%s", tag, cc))
    plot_gsea_dot(g,   sprintf("GSEA %s - %s", cc, tag), paste0(stem, "_dot"))
    plot_gsea_curves(g, sprintf("GSEA %s - %s", cc, tag), paste0(stem, "_curve"))
    plot_nes_bar(g,    sprintf("GSEA %s - %s", cc, tag), paste0(stem, "_nes"))
    if (!is.null(g) && nrow(as.data.frame(g)) > 0) {
      d <- as.data.frame(g); d$contrast <- tag; d$collection <- cc
      summary_store[[paste(tag, cc, sep = "|")]] <<- d
    }
  }

  for (thr in lfc_thresholds) {
    lists <- deg_lists(df, thr)
    for (dr in c("up", "down")) {
      ora <- run_ora(lists[[dr]], universe, hallmark_t2g)
      for (cc in collections) {
        o <- ora[[cc]]
        write_res(o, file.path(out_dir, "tables",
                   sprintf("ora_%s_%s_thr%s_%s.csv", tag, dr, thr_tag(thr), cc)))
        plot_ora_dot(o, sprintf("ORA %s %s (|LFC|>%.2f) - %s", cc, dr, thr, tag),
                     file.path(out_dir, "figures",
                       sprintf("ora_%s_%s_thr%s_%s_dot", tag, dr, thr_tag(thr), cc)))
      }
    }
  }
}

for (tag in names(contrasts))
  tryCatch(run_contrast(tag), error = function(e) NULL)

if (length(summary_store)) {
  all_gsea <- dplyr::bind_rows(summary_store)
  saveRDS(all_gsea, file.path(out_dir, "enrichment_summary_data.rds"))
  write.csv(all_gsea, file.path(out_dir, "tables", "gsea_all_contrasts_combined.csv"), row.names = FALSE)
}
