-------------------------------------------------
## Step 0: Data preparation (used by all figures)
-------------------------------------------------

# Per-site consensus, S01
S01_consensus_DRACH <- data_site_proba_long %>%
  filter(condition == "S01") %>%
  group_by(transcript_id, transcript_position, kmer) %>%
  summarise(
    consensus_prob_S01  = mean(probability_modified, na.rm = TRUE),
    consensus_ratio_S01 = mean(mod_ratio, na.rm = TRUE),
    .groups = "drop"
  )

# Per-site consensus, S02
S02_consensus_DRACH <- data_site_proba_long %>%
  filter(condition == "S02") %>%
  group_by(transcript_id, transcript_position, kmer) %>%
  summarise(
    consensus_prob_S02  = mean(probability_modified, na.rm = TRUE),
    consensus_ratio_S02 = mean(mod_ratio, na.rm = TRUE),
    .groups = "drop"
  )

# Join per site + duplicate check (both must print 0)
combined_with_mean_DRACH <- full_join(
  S01_consensus_DRACH,
  S02_consensus_DRACH,
  by = c("transcript_id", "transcript_position", "kmer")
)

S01_consensus_DRACH %>%
  count(transcript_id, transcript_position, kmer) %>%
  filter(n > 1)
S02_consensus_DRACH %>%
  count(transcript_id, transcript_position, kmer) %>%
  filter(n > 1)

# Sites per kmer
kmer_counts <- combined_with_mean_DRACH %>%
  count(kmer, sort = TRUE) %>%
  mutate(percent = 100 * n / sum(n))

# Per-kmer summary: frequency + mean probability per condition + delta
total_sites <- nrow(combined_with_mean_DRACH)

rep_n <- data_site_proba_long %>%
  filter(condition %in% c("S01", "S02")) %>%
  count(kmer, name = "n_replicates_S01_S02")

motif_table <- combined_with_mean_DRACH %>%
  mutate(delta_prob = consensus_prob_S02 - consensus_prob_S01) %>%
  group_by(kmer) %>%
  summarise(
    n          = n(),
    percent    = 100 * n / total_sites,
    S01        = mean(consensus_prob_S01, na.rm = TRUE),
    S02        = mean(consensus_prob_S02, na.rm = TRUE),
    mean_delta = mean(delta_prob, na.rm = TRUE),
    .groups    = "drop"
  ) %>%
  filter(n >= 50) %>%
  left_join(rep_n, by = "kmer") %>%
  arrange(desc(mean_delta))



--------------------------------------------------------------------------
## (Figure) Bar chart: number of m6A sites per DRACH motif (with % labels)
--------------------------------------------------------------------------
kmer_counts_plot <- kmer_counts %>%
  mutate(label = paste0(round(percent, 1), "%"))

ggplot(kmer_counts_plot,
       aes(x = reorder(kmer, n), y = n)) +
  geom_col(fill = "#CDC673", width = 0.8) +
  geom_text(aes(label = label), hjust = -0.15, size = 4) +
  coord_flip() +
  labs(
    title = "Distribution of DRACH motifs",
    subtitle = "S01 vs S02 consensus m6A sites",
    x = "Motif",
    y = "Number of m6A sites"
  ) +
  expand_limits(y = max(kmer_counts_plot$n) * 1.1) +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 14, face = "italic"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )


-----------------------------------------------------------------
## (Figure) Violin: modification probability per kmer, S01 vs S02
-----------------------------------------------------------------
plot_df <- data_site_proba_long %>%
  filter(condition %in% c("S01", "S02"),
         kmer %in% motif_table$kmer)

ggplot(plot_df,
       aes(x = condition, y = probability_modified, fill = condition)) +
  geom_violin() +
  facet_wrap(~kmer) +
  labs(x = "Condition", y = "Modification probability")


---------------------------------------------------------------------
(Figure) Violin: modification probability per kmer, S01 vs S02 vs S03
---------------------------------------------------------------------
plot_df <- data_site_proba_long %>%
  filter(condition %in% c("S01", "S02", "S03")) %>%
  mutate(condition = factor(condition, levels = c("S01", "S02", "S03")))

p <- ggplot(plot_df,
            aes(x = condition, y = probability_modified, fill = condition)) +
  geom_violin(trim = FALSE, scale = "width") +
  facet_wrap(~ kmer, ncol = 3) +
  labs(x = NULL, y = "Modification probability", fill = "Condition") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "white"),
    strip.text = element_text(size = 14, face = "bold"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "right"
  )

p

ggsave("figure2_motif_violin.pdf", p, width = 9, height = 11,
       units = "in", device = cairo_pdf)
ggsave("figure2_motif_violin.png", p, width = 9, height = 11,
       units = "in", dpi = 300)


-------------------------------------------------------------------
##(Figure) Bar chart: sites per motif with "% | Δ probability" labels
-------------------------------------------------------------------
motif_table_plot <- motif_table %>%
  arrange(n) %>%
  mutate(
    kmer = factor(kmer, levels = kmer),
    label = paste0(
      round(percent, 1), "% | ",
      ifelse(mean_delta >= 0, "+", ""),
      round(mean_delta, 3)
    )
  )

ggplot(motif_table_plot,
       aes(x = kmer, y = n)) +
  geom_col(fill = "#C9C46B", color = "white", width = 0.8) +
  geom_text(aes(label = label), hjust = -0.05, size = 4.5, colour = "grey30") +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(
    title = "Distribution of DRACH motifs",
    subtitle = "S01 vs S02 consensus m6A sites",
    x = "Motif",
    y = "Number of m6A sites"
  ) +
  theme_bw(base_size = 16) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 20),
    plot.subtitle = element_text(hjust = 0.5, size = 14, face = "italic"),
    axis.title = element_text(colour = "black", face = "bold", size = 18),
    axis.text = element_text(colour = "black"),
    panel.grid.minor = element_blank()
  )

