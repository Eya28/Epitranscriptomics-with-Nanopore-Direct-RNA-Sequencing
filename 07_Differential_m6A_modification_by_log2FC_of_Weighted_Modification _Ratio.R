# Differential m6A modification by log2FC of Weighted Modification Ratio (WMR)

## Setup, WMR per condition, and control WMR

```{r}
#| label: wmr-setup-control

# WMR workflow (m6AnetAnalyzer):
# - calculate_weighted_mod_ratio(): sum(mod_ratio) / transcript_length
# - log2fc_weighted_mod_ratio(): log2((WMR_cond2 + 1e-6)/(WMR_cond1 + 1e-6))
# Transcripts with |log2FC(WMR)| > lfc_cut are flagged (no p-value).

out_dir <- "m6a_log2fc_WMR_results"
prob_cut <- 0.90 # m6Anet probability_modified threshold (package default)
lfc_cut <- 1.0 # |log2FC(WMR)| cutoff to flag a transcript (no p-value)

control <- "S01"
contrasts <- c("S02", "S03", "S04", "S05")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


dat <- data_site_proba_long

dat <- dat %>%
  rename(ensembl_transcript_id = transcript_id, ensembl_gene_id = ens_gene_id,
         ensembl_transcript_name = gene_name_id, ensembl_gene_name = gene_name,
         gene_biotype = gene_type, transcript_length = gene_id) %>%
  mutate(transcript_length = as.numeric(transcript_length))

wmr_pooled <- function(cond) dat %>% filter(condition == cond) %>%
  filter_m6a_sites(prob_modified = prob_cut) %>%
  calculate_weighted_mod_ratio(mod_ratio_column = "mod_ratio", tx_info = FALSE)

ctrl_wmr <- wmr_pooled(control)
write.csv(ctrl_wmr, file.path(out_dir, "WMR_S01.csv"), row.names = FALSE)
```

## log2FC(WMR) per contrast: result tables and top-transcript plots

```{r}
#| label: wmr-log2fc

run_one <- function(expt) {
  expt_wmr <- wmr_pooled(expt)
  write.csv(expt_wmr, file.path(out_dir, paste0("WMR_", expt, ".csv")), row.names = FALSE)

  res <- log2fc_weighted_mod_ratio(ctrl_wmr, expt_wmr, control, expt)
  res$direction <- ifelse(res$log2fc_weighted_mod_ratio > lfc_cut, "Hypermethylated",
                          ifelse(res$log2fc_weighted_mod_ratio < -lfc_cut, "Hypomethylated", "NS"))
  res <- res[order(-res$log2fc_weighted_mod_ratio), ]

  write.csv(res, file.path(out_dir, paste0("log2fcWMR_", expt, "_vs_", control, "_all.csv")), row.names = FALSE)
  write.csv(subset(res, abs(log2fc_weighted_mod_ratio) > lfc_cut),
            file.path(out_dir, paste0("log2fcWMR_", expt, "_vs_", control, "_flagged.csv")), row.names = FALSE)

  cat(sprintf("=== %s vs %s ===
 common=%d | |log2FC|>%.1f : hyper=%d hypo=%d
",
              expt, control, nrow(res), lfc_cut,
              sum(res$direction=="Hypermethylated"), sum(res$direction=="Hypomethylated")))

  try({
    top <- rbind(head(subset(res, direction=="Hypermethylated"), 20),
                 tail(subset(res, direction=="Hypomethylated"), 20))
    if (nrow(top) > 0) {
      p <- ggplot(top, aes(reorder(ensembl_transcript_name, log2fc_weighted_mod_ratio),
                           log2fc_weighted_mod_ratio, fill = direction)) +
        geom_col() + coord_flip() +
        geom_hline(yintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", color = "grey40") +
        scale_fill_manual(values = c(Hypermethylated="#D55E00", Hypomethylated="#0072B2")) +
        labs(title = paste0(expt, " vs ", control), x = NULL,
             y = paste0("log2FC WMR (", expt, " / ", control, ")"), fill = NULL) +
        theme_bw(base_size = 22)
      ggsave(file.path(out_dir, paste0("top_log2fcWMR_", expt, "_vs_", control, ".png")),
             p, width = 16, height = 14, dpi = 300)
    }
  }, silent = FALSE)

  invisible(res)
}


res_s02 <- run_one("S02")
res_s03 <- run_one("S03")
res_s04 <- run_one("S04")
res_s05 <- run_one("S05")
```

## Additional WMR plots across all conditions

```{r}
#| label: wmr-extra-libs

library(ggridges)
library(ComplexUpset)
```

## WMR matrix and heatmap: all transcripts complete across conditions

```{r}
#| label: wmr-heatmap-all

outdir <- "visuels_multi_echantillons"
dir.create(outdir, showWarnings = FALSE)

prob_cut <- 0.90
lfc_cut <- 1.0
control <- "S01"
conds <- c("S01","S02","S03","S04","S05")
contrasts <- setdiff(conds, control)

court <- c("S01"="S01", "S02"="S02", "S03"="S03",
           "S04"="S04", "S05"="S05") # display labels; edit to rename conditions


id_cols <- c("ensembl_transcript_name","ensembl_transcript_id","ensembl_gene_id",
             "ensembl_gene_name","gene_biotype","transcript_length")


# 2. WMR per transcript and per condition (replicates pooled;
#    WMR = sum(mod_ratio of sites with proba >= 0.90) / transcript length)
wmr_of <- function(cond) {
  dat |>
    dplyr::filter(probability_modified >= prob_cut, condition == cond) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(id_cols))) |>
    dplyr::summarise(wmr = sum(mod_ratio) / dplyr::first(transcript_length),
                     .groups = "drop") |>
    dplyr::mutate(condition = cond)
}

wmr_long <- dplyr::bind_rows(lapply(conds, wmr_of))

# Matrix transcript x condition
wmr_mat <- wmr_long |>
  tidyr::pivot_wider(id_cols = ensembl_transcript_id,
                     names_from = condition, values_from = wmr) |>
  tibble::column_to_rownames("ensembl_transcript_id")
wmr_mat <- wmr_mat[, conds]


mat_full <- as.matrix(wmr_mat[complete.cases(wmr_mat), ])
colnames(mat_full) <- court[colnames(mat_full)]
cat(sprintf("Transcripts complete (%d conditions) : %d
", length(conds), nrow(mat_full)))

## Heatmaps: z-score per transcript and raw WMR (log)

png(file.path(outdir, "heatmap_zscore.png"), width = 1500, height = 2000, res = 200)
pheatmap(mat_full,
         scale = "row",
         clustering_distance_rows = "correlation",
         clustering_distance_cols = "correlation",
         clustering_method = "ward.D2",
         show_rownames = FALSE, angle_col = 45,
         main = sprintf("WMR z-score per transcript (%d common transcripts)", nrow(mat_full)))
dev.off()
```

## WMR heatmap: top 40 most variable transcripts

```{r}
#| label: wmr-heatmap-top40

wmr_of <- function(cond) {
  dat |>
    dplyr::filter(probability_modified >= prob_cut, condition == cond) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(id_cols))) |>
    dplyr::summarise(wmr = sum(mod_ratio) / dplyr::first(transcript_length),
                     .groups = "drop") |>
    dplyr::mutate(condition = cond)
}
wmr_long <- dplyr::bind_rows(lapply(conds, wmr_of))

# Matrix transcript x condition — keeping the transcript name (gene + isoform)
wmr_mat <- wmr_long |>
  tidyr::pivot_wider(id_cols = c(ensembl_transcript_id, ensembl_transcript_name),
                     names_from = condition, values_from = wmr)

wmr_mat <- wmr_mat[complete.cases(wmr_mat[, conds]), ]

labels_lignes <- ifelse(is.na(wmr_mat$ensembl_transcript_name) | wmr_mat$ensembl_transcript_name == "",
                        wmr_mat$ensembl_transcript_id,
                        wmr_mat$ensembl_transcript_name)

mat_full <- as.matrix(wmr_mat[, conds])
rownames(mat_full) <- make.unique(labels_lignes)
colnames(mat_full) <- court[colnames(mat_full)]
cat(sprintf("Transcripts complete (%d conditions) : %d
", length(conds), nrow(mat_full)))

## Selection of top 40 transcripts

variabilite <- apply(log10(mat_full + 1e-9), 1, var)
top40 <- names(sort(variabilite, decreasing = TRUE))[1:40]
mat_top <- mat_full[top40, ]


ordre_col <- c("S02", "S03", "S01", "S04", "S05")

mat_top <- mat_top[, ordre_col]



## Heatmap z-score: top 40
png(file.path(outdir, "heatmap_zscore_top40.png"), width = 1450, height = 2200, res = 200)
pheatmap(mat_top, scale = "row",
         clustering_distance_rows = "correlation",
         clustering_distance_cols = "correlation",
         clustering_method = "ward.D2",
         show_rownames = TRUE, fontsize_row = 8, angle_col = 45,
         main = "WMR z-score - top 40 most variable transcripts")
dev.off()

pdf(file.path(outdir, "heatmap_zscore_top40.pdf"), width = 7, height = 11)
pheatmap(mat_top, scale = "row",
         clustering_distance_rows = "correlation",
         clustering_distance_cols = "correlation",
         clustering_method = "ward.D2",
         show_rownames = TRUE, fontsize_row = 8, angle_col = 45,
         main = "WMR z-score - top 40 most variable transcripts")
dev.off()
```
