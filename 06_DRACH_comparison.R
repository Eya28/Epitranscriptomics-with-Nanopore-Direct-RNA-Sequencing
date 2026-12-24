## Pairwise DRACH motif frequency comparison (S01 vs each other condition)

```{r}
#| label: motif-frequency-pairwise

# For each condition pair (S01 vs S02, S01 vs S03, ...): per-site consensus
# tables joined on site + kmer, motif frequency table with % labels, and the
# labelled DRACH motif bar chart. One figure per pair, saved as
# motif_freq_<cond1>_vs_<cond2>.png.

pair_conditions <- list(
  c("S01", "S02"),
  c("S01", "S03"),
  c("S01", "S04"),
  c("S01", "S05")
)

dir.create("Motif_frequency_pairwise", showWarnings = FALSE)

for (pair in pair_conditions) {

  cond1 <- pair[1]
  cond2 <- pair[2]

  consensus_1 <- data_site_proba_long %>%
    filter(condition == cond1) %>%
    group_by(transcript_id, transcript_position, kmer) %>%
    summarise(
      consensus_prob_1 = mean(probability_modified, na.rm = TRUE),
      consensus_ratio_1 = mean(mod_ratio, na.rm = TRUE),
      .groups = "drop"
    )

  consensus_2 <- data_site_proba_long %>%
    filter(condition == cond2) %>%
    group_by(transcript_id, transcript_position, kmer) %>%
    summarise(
      consensus_prob_2 = mean(probability_modified, na.rm = TRUE),
      consensus_ratio_2 = mean(mod_ratio, na.rm = TRUE),
      .groups = "drop"
    )

  combined_pair <- full_join(
    consensus_1,
    consensus_2,
    by = c("transcript_id", "transcript_position", "kmer"))

  kmer_counts_pair <- combined_pair %>%
    count(kmer, sort = TRUE) %>%
    mutate(
      percent = 100 * n / sum(n),
      label = paste0(round(percent, 1), "%")
    )

  p_pair <- ggplot(kmer_counts_pair,
                   aes(x = reorder(kmer, n),
                       y = n)) +

    geom_col(
      fill = "#CDC673",
      width = 0.8
    ) +

    geom_text(
      aes(label = label),
      hjust = -0.15,
      size = 4
    ) +

    coord_flip() +

    labs(
      title = "Distribution of DRACH motifs",
      subtitle = paste0(cond1, " vs ", cond2, " consensus m6A sites"),
      x = "Motif",
      y = "Number of m6A sites"
    ) +

    expand_limits(y = max(kmer_counts_pair$n) * 1.1) +

    theme_bw(base_size = 14) +
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5,
        size = 16),
      plot.subtitle = element_text(hjust = 0.5, size = 14, face = "italic"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank()
    )

  print(p_pair)

  ggsave(
    filename = file.path(
      "Motif_frequency_pairwise",
      paste0("motif_freq_", cond1, "_vs_", cond2, ".png")
    ),
    plot = p_pair,
    width = 9,
    height = 11,
    units = "in",
    dpi = 300
  )
}
```
