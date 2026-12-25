---
title: "deseq"
format: html
editor: visual
---

#Gene expression analysis for RNA002 and RNA004 data using DESeq2.

```{r}
suppressPackageStartupMessages({
  library(data.table); library(DESeq2); library(ggplot2)
  library(pheatmap); library(RColorBrewer); library(ggrepel)
})
```

```{r}

#genotype_samples <- data.frame(
#  sample    = c("S01_1","S01_2","S01_3","S02_1","S02_2","S02_3","S03_1","S03_2","S03_3"),
#  condition = c("S01","S01","S01","S02","S02","S02","S03","S03","S03"),
#  file      = c(
 #   "/path/to/counts/S01_REP1/nanocount/tx_counts.tsv",
 #   "/path/to/counts/S01_REP2/nanocount/tx_counts.tsv",
 #   "/path/to/counts/S01_REP3/nanocount/tx_counts.tsv",
 #   "/path/to/counts/S02_REP1/nanocount/tx_counts.tsv",
#    "/path/to/counts/S02_REP2/nanocount/tx_counts.tsv",
#    "/path/to/counts/S02_REP3/nanocount/tx_counts.tsv",
#    "/path/to/counts/S03_REP1/nanocount/tx_counts.tsv",
#    "/path/to/counts/S03_REP2/nanocount/tx_counts.tsv",
#    "/path/to/counts/S03_REP3/nanocount/tx_counts.tsv"),
#  stringsAsFactors = FALSE)


#genotype_samples <- data.frame(
#  sample    = c("S01_1","S01_2","S01_3","S04_1","S04_2","S04_3","S05_1","S05_2","S05_3"),
#  condition = c("S01","S01","S01","S04","S04","S04","S05","S05","S05"),
#  file      = c(
#    "/path/to/counts/S01_REP1/nanocount/tx_counts.tsv",
#    "/path/to/counts/S01_REP2/nanocount/tx_counts.tsv",
#    "/path/to/counts/S01_REP3/nanocount/tx_counts.tsv",
#   "/path/to/counts/S04_REP1/nanocount/tx_counts.tsv",
#    "/path/to/counts/S04_REP2/nanocount/tx_counts.tsv",
#    "/path/to/counts/S04_REP3/nanocount/tx_counts.tsv",
#    "/path/to/counts/S05_REP1/nanocount/tx_counts.tsv",
#    "/path/to/counts/S05_REP2/nanocount/tx_counts.tsv",
#    "/path/to/counts/S05_REP3/nanocount/tx_counts.tsv"),
#  stringsAsFactors = FALSE)


genotype_samples <- data.frame(
  sample    = c("S01_1","S01_2","S01_3","S02_1","S02_2","S02_3","S03_1","S03_2","S03_3", "S05_1","S05_2", "S05_3", "S04_1", "S04_2", "S04_3" ),
  condition = c("S01","S01","S01","S02","S02","S02","S03","S03","S03","S05","S05","S05","S04", "S04", "S04" ),
  file      = c(
    "/path/to/output/S01_R4/nanocount/tx_counts.tsv",
    "/path/to/output/S01_R5/nanocount/tx_counts.tsv",
    "/path/to/output/S01_R7/nanocount/tx_counts.tsv",
    "/path/to/output/S02_R5/nanocount/tx_counts.tsv",
    "/path/to/output/S02_R6/nanocount/tx_counts.tsv",
    "/path/to/output/S02_R7/nanocount/tx_counts.tsv",
    "/path/to/output/S03_R5/nanocount/tx_counts.tsv",
    "/path/to/output/S03_R6/nanocount/tx_counts.tsv",
    "/path/to/output/S03_R7/nanocount/tx_counts.tsv",
    "/path/to/output/S05_R4/nanocount/tx_counts.tsv",
    "/path/to/output/S05_R5/nanocount/tx_counts.tsv",
    "/path/to/output/S05_R7/nanocount/tx_counts.tsv",
    "/path/to/output/S04_R6/nanocount/tx_counts.tsv",
    "/path/to/output/S04_R5/nanocount/tx_counts.tsv",
    "/path/to/output/S04_R7/nanocount/tx_counts.tsv"),
  stringsAsFactors = FALSE)








#GENOTYPE_REF <- "T1"  
GENOTYPE_REF <- "S01"  



RUN_TRANSCRIPT_LEVEL <- TRUE    

# filter
MIN_COUNT   <- 10               
MIN_SAMPLES <- 3                
PADJ_CUTOFF <- 0.05             
LFC_CUTOFF  <- 1                

# number of genes taken into account for the heatmaps
N_VAR <- 200                    # unsupervised heatmap
N_DE  <- 30                     # supervised heatmap


EXCLUDE_MT <- FALSE
SAVE_SVG <- TRUE  
```

```{r}
OUT_DIR  <- "/path/to/output/data_analysis_R/deseq2/deseq2_results" 
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
FIG_DIR <- file.path(OUT_DIR, "figures"); dir.create(FIG_DIR, showWarnings = FALSE)
TAB_DIR <- file.path(OUT_DIR, "tables");  dir.create(TAB_DIR, showWarnings = FALSE)
LOG_DIR <- file.path(OUT_DIR, "logs");    dir.create(LOG_DIR, showWarnings = FALSE)

OKABE <- c("#0072B2","#D55E00","#009E73","#CC79A7","#E69F00","#56B4E9","#F0E442","#000000")  # colourblind-safe


```

```{r}
# NanoCount transcript names come as "tx|gene|...|symbol|...|biotype".
# Positions we care about: 1 = transcript, 2 = gene, 6 = symbol, 8 = biotype.
parse_tx_name <- function(x) {
  parts <- strsplit(x, "|", fixed = TRUE)
  g <- function(p, i) if (length(p) >= i) p[i] else NA_character_
  data.table(tx_id   = vapply(parts, g, "", 1),
             gene_id = vapply(parts, g, "", 2),
             symbol  = vapply(parts, g, "", 6),
             biotype = vapply(parts, g, "", 8))
}

# Reads one NanoCount .tsv, returns a clean per-transcript count table.
read_nanocount <- function(path) {
  if (!file.exists(path)) stop("File not found: ", path)
  first <- readLines(path, n = 3)
  dec <- if (any(grepl("[0-9],[0-9]", first))) "," else "."   # decimal comma vs point
  dt <- fread(path, sep = "\t", header = TRUE, dec = dec, showProgress = FALSE)
  nm <- tolower(names(dt))
  c_tx  <- names(dt)[which(nm %in% c("transcript_name","transcript","name"))[1]]
  c_est <- names(dt)[which(nm %in% c("est_count","est_counts","count","counts"))[1]]
  if (is.na(c_tx) || is.na(c_est))
    stop("Missing transcript_name/est_count in ", path, "; cols: ", paste(names(dt), collapse=", "))
  meta <- parse_tx_name(dt[[c_tx]])
  meta[, est := as.integer(round(as.numeric(dt[[c_est]])))]   
  meta[is.na(est), est := 0L]
  meta
}
# catches MT genes whether they show up as symbol (MT-ND1) or biotype (Mt_rRNA)
is_mito <- function(symbol, biotype)
  grepl("^MT-", symbol, ignore.case = TRUE) | grepl("mt_rrna|mt_trna|^mt-", biotype, ignore.case = TRUE)


## per-sample files -> transcript- and gene-level count matrices
build_matrices <- function(samples, data_dir) {
  per <- lapply(seq_len(nrow(samples)), function(i) {
    p <- samples$file[i]; if (!grepl("^(/|[A-Za-z]:)", p)) p <- file.path(data_dir, p)  
    d <- read_nanocount(p); d[, sample := samples$sample[i]]; d
  })
  all <- rbindlist(per, use.names = TRUE)
  
# wide matrix: one row per transcript, one col per sample
txw <- dcast(all, tx_id ~ sample, value.var = "est", fun.aggregate = sum, fill = 0)
txm_meta <- unique(all[, .(tx_id, gene_id, symbol, biotype)], by = "tx_id")
  txm_meta <- txm_meta[match(txw$tx_id, txm_meta$tx_id)]
  txmat <- as.matrix(txw[, samples$sample, with = FALSE]); rownames(txmat) <- txw$tx_id
  gnw <- dcast(all, gene_id ~ sample, value.var = "est", fun.aggregate = sum, fill = 0)  # sum tx -> gene
  gn_meta <- all[, .(symbol = symbol[1], biotype = biotype[1]), by = gene_id]
  gn_meta <- gn_meta[match(gnw$gene_id, gn_meta$gene_id)]
  gnmat <- as.matrix(gnw[, samples$sample, with = FALSE]); rownames(gnmat) <- gnw$gene_id
  list(tx = txmat, tx_meta = txm_meta, gene = gnmat, gene_meta = gn_meta)
}


## figure helpers (PNG + optional SVG)
save_gg <- function(name, gg, w=6, h=5) {
  ggsave(file.path(FIG_DIR, paste0(name,".png")), gg, width=w, height=h, dpi=150)
  if (SAVE_SVG) ggsave(file.path(FIG_DIR, paste0(name,".svg")), gg, width=w, height=h)
}
save_base <- function(name, fun, w=6, h=5) {
  png(file.path(FIG_DIR, paste0(name,".png")), width=w, height=h, units="in", res=150); fun(); dev.off()
  if (SAVE_SVG) { svg(file.path(FIG_DIR, paste0(name,".svg")), width=w, height=h); fun(); dev.off() }
}





plot_pca <- function(vsd, tag) {
  pd <- plotPCA(vsd, intgroup="condition", returnData=TRUE)
  pv <- round(100*attr(pd,"percentVar"))
  p <- ggplot(pd, aes(PC1, PC2, color=condition, label=name)) +
    geom_point(size=3) + scale_color_manual(values=OKABE) +
    xlab(paste0("PC1: ",pv[1],"% var")) + ylab(paste0("PC2: ",pv[2],"% var")) +
    ggtitle(paste0("PCA — ", tag)) +
    theme_bw(base_size=12) + coord_fixed() +
    theme(text=element_text(family="Liberation Sans"))
  if (HAS_REPEL) p + ggrepel::geom_text_repel(size=3, show.legend=FALSE, max.overlaps=Inf)
  else p + geom_text(vjust=-0.8, size=3, show.legend=FALSE)
}
plot_volcano <- function(tab, lv, ref) {
  d <- tab; d$lfc <- d$log2FC_raw; d$nlp <- -log10(d$pvalue)   # volcano uses raw (MLE) LFC
  d <- d[is.finite(d$lfc) & is.finite(d$nlp), , drop=FALSE]
  d$sig <- "ns"
  d$sig[d$padj<PADJ_CUTOFF & d$lfc> LFC_CUTOFF] <- "up"
  d$sig[d$padj<PADJ_CUTOFF & d$lfc< -LFC_CUTOFF] <- "down"
  nu <- sum(d$sig=="up"); nd <- sum(d$sig=="down")
  lab <- head(d[d$sig!="ns",][order(d[d$sig!="ns",]$padj),], 15)
  p <- ggplot(d, aes(lfc, nlp, color=sig)) +
    geom_point(alpha=0.6, size=1.4) +
    scale_color_manual(values=c(ns="grey70", up="#D55E00", down="#0072B2"), name=NULL,
                       labels=c(ns="ns", up=paste0("up (",nu,")"), down=paste0("down (",nd,")"))) +
    geom_vline(xintercept=c(-LFC_CUTOFF,LFC_CUTOFF), linetype=2, color="grey40") +
    geom_hline(yintercept=-log10(PADJ_CUTOFF), linetype=2, color="grey40") +
    labs(x="log2 fold change (MLE)", y="-log10 p-value", title=paste(lv,"vs",ref)) +
    theme_bw(base_size=12) + theme(text=element_text(family="Liberation Sans"))
  if (nrow(lab)>0) {
    lab$label <- ifelse(is.na(lab$symbol)|lab$symbol %in% c("","-"), lab$feature, lab$symbol)
    if (HAS_REPEL) p <- p + ggrepel::geom_text_repel(data=lab, aes(label=label), size=2.8,
                                                     max.overlaps=Inf, show.legend=FALSE, color="black")
    else p <- p + geom_text(data=lab, aes(label=label), size=2.6, vjust=-0.6, show.legend=FALSE, color="black")
  }
  p
}
```

```{r}
# heatmap from VST; z-score per gene so colour = relative up/down, not absolute level
heatmap_from_vst <- function(vsd, genes, coldata, meta, key_col, name, title,
                             cluster_cols = TRUE, show_rownames = FALSE) {
  m <- assay(vsd)[genes, , drop = FALSE]
  m <- m[matrixStats::rowVars(m) > 0, , drop = FALSE]      # drop flat rows (can't z-score)
  z <- t(scale(t(m)))
  ann_c <- data.frame(condition = coldata$condition); rownames(ann_c) <- rownames(coldata)
  ord <- if (cluster_cols) TRUE else order(coldata$condition)
  mat <- if (cluster_cols) z else z[, order(coldata$condition), drop=FALSE]
  ann_colors <- list(condition = setNames(OKABE[seq_along(levels(coldata$condition))],
                                           levels(coldata$condition)))
  rn <- rownames(mat)
  if (show_rownames) {
    sym <- meta$symbol[match(rn, meta[[key_col]])]
    rn <- ifelse(is.na(sym)|sym %in% c("","-"), rn, sym)    # label rows with gene symbol
  }
  cols <- colorRampPalette(rev(brewer.pal(11,"RdBu")))(255)
  save_base(name, function() {
    pheatmap(mat, color=cols, cluster_cols=cluster_cols, cluster_rows=TRUE,
             show_rownames=show_rownames, labels_row=if(show_rownames) rn else NULL,
             annotation_col=ann_c, annotation_colors=ann_colors,
             main=title, fontsize=8, fontsize_row=7, border_color=NA)
  }, w=6.5, h=if(show_rownames) 6.5 else 5.5)
}


##  DESeq2 on one matrix (called per experiment x level) + its outputs
run_deseq <- function(count_mat, samples, ref_level, meta, key_col, tag) {
  coldata <- data.frame(row.names = samples$sample, condition = factor(samples$condition))
  coldata <- coldata[colnames(count_mat), , drop = FALSE]
  coldata$condition <- relevel(coldata$condition, ref = ref_level)

  keep <- rowSums(count_mat >= MIN_COUNT) >= MIN_SAMPLES   # this is to drop barely-detected features
  count_mat <- count_mat[keep, , drop = FALSE]
  meta_f <- meta[match(rownames(count_mat), meta[[key_col]])]

  dds <- DESeqDataSetFromMatrix(countData=count_mat, colData=coldata, design=~condition)

  
  
# size factors: poscounts handles the zeros default median-of-ratios chokes on.
  mt <- is_mito(meta_f$symbol, meta_f$biotype)
  has_sf <- function(d) !is.null(sizeFactors(d)) && all(is.finite(sizeFactors(d)))
  if (EXCLUDE_MT && any(!mt)) {
    d2 <- tryCatch(estimateSizeFactors(dds, type="poscounts", controlGenes=which(!mt)), error=function(e) NULL)
    if (!is.null(d2) && has_sf(d2)) dds <- d2
  }
  if (!has_sf(dds)) {
    d2 <- tryCatch(estimateSizeFactors(dds, type="poscounts"), error=function(e) NULL)
    if (!is.null(d2) && has_sf(d2)) dds <- d2
  }
  if (!has_sf(dds)) dds <- estimateSizeFactors(dds, type="iterate")

  # QC table: lib size, size factor, MT fraction (a high MT fraction in one sample is a flag)
  lib <- colSums(counts(dds))
  mtf <- if (any(mt)) colSums(counts(dds)[mt,,drop=FALSE])/lib else rep(0, ncol(dds))
  fwrite(data.frame(sample=colnames(dds), condition=as.character(coldata$condition),
                    lib_size=lib, size_factor=sizeFactors(dds), mt_fraction=round(mtf,4)),
         file.path(TAB_DIR, paste0(tag,"_QC_sizefactors.csv")))

  dds <- DESeq(dds) 

  norm <- counts(dds, normalized=TRUE)
  fwrite(data.frame(feature=rownames(norm), symbol=meta_f$symbol, biotype=meta_f$biotype, norm, check.names=FALSE),
         file.path(TAB_DIR, paste0(tag,"_normalized_counts.csv")))
  vsd <- tryCatch(vst(dds, blind=TRUE), error=function(e) varianceStabilizingTransformation(dds, blind=TRUE))
  fwrite(data.frame(feature=rownames(assay(vsd)), symbol=meta_f$symbol, assay(vsd), check.names=FALSE),
         file.path(TAB_DIR, paste0(tag,"_vst.csv")))

  
  # QC figures + unsupervised heatmap (most variable genes, labels not used here still)
  save_gg(paste0(tag,"_PCA"), plot_pca(vsd, tag))
  save_base(paste0(tag,"_dispersion"), function() plotDispEsts(dds))
  sd <- dist(t(assay(vsd)))
  save_base(paste0(tag,"_sampleDist"), function() {
    pheatmap(as.matrix(sd), clustering_distance_rows=sd, clustering_distance_cols=sd,
             col=colorRampPalette(rev(brewer.pal(9,"Blues")))(255), main=paste0("Sample distance — ", tag))
  })
  vg <- head(order(matrixStats::rowVars(assay(vsd)), decreasing=TRUE), N_VAR)
  topvar <- rownames(assay(vsd))[vg]
  fwrite(data.frame(feature=topvar, symbol=meta_f$symbol[match(topvar, meta_f[[key_col]])]),
         file.path(TAB_DIR, paste0(tag,"_topvar_genes.csv")))
  heatmap_from_vst(vsd, topvar, coldata, meta_f, key_col,
                   paste0(tag,"_heatmap_unsupervised"),
                   sprintf("Unsupervised — top %d variable (%s)", length(topvar), tag),
                   cluster_cols=TRUE, show_rownames=FALSE)


# each non-baseline group vs baseline
  lvls <- levels(coldata$condition); rn <- resultsNames(dds)
  for (lv in setdiff(lvls, ref_level)) {
    coef <- paste0("condition_", lv, "_vs_", ref_level)
    res <- results(dds, contrast=c("condition", lv, ref_level), alpha=PADJ_CUTOFF)
    # shrunk LFC for MA/ranking: apeglm, else ashr, else normal
    rs <- tryCatch({
      if (coef %in% rn) lfcShrink(dds, coef=coef, type="apeglm", quiet=TRUE)
      else lfcShrink(dds, contrast=c("condition",lv,ref_level), type="ashr", quiet=TRUE)
    }, error=function(e) lfcShrink(dds, contrast=c("condition",lv,ref_level), type="normal", quiet=TRUE))

    out <- data.frame(
      feature=rownames(res),
      symbol=meta_f$symbol[match(rownames(res), meta_f[[key_col]])],
      biotype=meta_f$biotype[match(rownames(res), meta_f[[key_col]])],
      baseMean=res$baseMean, log2FC_raw=res$log2FoldChange,
      log2FC_shrunk=rs$log2FoldChange[match(rownames(res), rownames(rs))],
      lfcSE=res$lfcSE, stat=res$stat, pvalue=res$pvalue, padj=res$padj, check.names=FALSE)

# keep both raw (MLE) and shrunk LFC: shrunk is good for ranking/MA but pulls low-count features to ~0, so the raw value drives the volcano + significance call
    out <- out[order(out$padj, -abs(out$log2FC_shrunk)), ]
    base <- paste0(tag, "_", lv, "_vs_", ref_level)
    fwrite(out, file.path(TAB_DIR, paste0(base, "_DESeq2.csv")))

    sig <- out[!is.na(out$padj) & out$padj<PADJ_CUTOFF & abs(out$log2FC_raw)>LFC_CUTOFF, ]
    fwrite(sig, file.path(TAB_DIR, paste0(base, "_DEG_significant.csv")))

    save_base(paste0(base,"_MA"), function() plotMA(rs, ylim=c(-4,4), main=paste(lv,"vs",ref_level)))  # MA = shrunk
    save_gg(paste0(base,"_volcano"), plot_volcano(out, lv, ref_level))

# supervised heatmap: top DE genes for THIS contrast, only the two groups, columns in group order
    de_top <- head(sig$feature, N_DE)
    if (length(de_top) >= 2) {
      keep_s <- coldata$condition %in% c(ref_level, lv)
      vsd_sub <- vsd[, keep_s]
      cd_sub <- droplevels(coldata[keep_s, , drop=FALSE])
      cd_sub$condition <- relevel(cd_sub$condition, ref=ref_level)
      heatmap_from_vst(vsd_sub, de_top, cd_sub, meta_f, key_col,
                       paste0(base, "_heatmap_supervised"),
                       sprintf("Supervised — top %d DE (%s vs %s)", length(de_top), lv, ref_level),
                       cluster_cols=FALSE, show_rownames=TRUE)
    }
  }
  saveRDS(dds, file.path(OUT_DIR, paste0(tag, "_dds.rds")))
  invisible(dds)
}
```

```{r}
## run: each experiment at gene and (optionally) transcript level
if (!requireNamespace("matrixStats", quietly=TRUE))
  install.packages("matrixStats", repos="https://cloud.r-project.org")
run_experiment <- function(samples, ref, exp_name) {
  mats <- build_matrices(samples, DATA_DIR)
  run_deseq(mats$gene, samples, ref, mats$gene_meta, "gene_id", paste0(exp_name,"_gene"))
  if (RUN_TRANSCRIPT_LEVEL)
    run_deseq(mats$tx, samples, ref, mats$tx_meta, "tx_id", paste0(exp_name,"_transcript"))
}

HAS_REPEL <- requireNamespace("ggrepel", quietly = TRUE)
run_experiment(genotype_samples, GENOTYPE_REF, "genotype")


writeLines(capture.output(sessionInfo()), file.path(LOG_DIR, "sessionInfo.txt"))


```
