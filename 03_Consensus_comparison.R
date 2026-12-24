# Consensus comparison between conditions

## Per-site consensus tables (S01, S02)
*Note: the same per-site consensus is also built in the DRACH section
(`S01_consensus_DRACH`, `combined_with_mean_DRACH`). This chunk is kept
as the standalone version used by the plots below.*

```{r}
#| label: consensus-tables-s01-s02

#S01
S01_consensus <- data_site_proba_long %>%

  filter(condition == "S01") %>%

  group_by(
    transcript_id,
    transcript_position,
    kmer,
    probability_modified,
    mod_ratio) %>%
  summarise(
    consensus_prob_S01 = mean(probability_modified, na.rm = TRUE),
    consensus_ratio_S01 = mean(mod_ratio, na.rm = TRUE),
    .groups = "drop"
  )

S02_consensus <- data_site_proba_long %>%

  filter(condition == "S02") %>%

  group_by(
    transcript_id,
    transcript_position,
    kmer,
    probability_modified,
    mod_ratio
  ) %>%

  summarise(
    consensus_prob_S02 = mean(probability_modified, na.rm = TRUE),
    consensus_ratio_S02 = mean(mod_ratio, na.rm = TRUE),
    .groups = "drop"
  )

combined_with_mean <- full_join(
  S01_consensus,
  S02_consensus,
  by = c("transcript_id", "transcript_position")
)
```

## Scatter: consensus probability S01 vs S02 (plain)

```{r}
#| label: consensus-scatter-plain

ggplot(combined_with_mean) +

  geom_point(
    aes(
      x = consensus_prob_S01,
      y = consensus_prob_S02,
      color = ifelse(
        abs(consensus_prob_S01 - consensus_prob_S02) > 0.1,
        "yes",
        "no"
      )
    )
  ) +

  theme_bw() +

  scale_color_manual(
    values = c(
      "yes" = "red",
      "no" = "darkgrey"
    )
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed"
  )+
  labs(
    title = "Transcriptome-wide comparison of consensus m6A modification probabilities between S01 and S02",
    x = "Consensus m6A probability in S01",
    y = "Consensus m6A probability in S02"
  ) +

  theme(
    legend.position = "none"
  )
```

## Scatter: consensus probability S01 vs S02 (with site-count annotations)

```{r}
#| label: consensus-scatter-annotated

# Same plot as above, with the number of sites above the diagonal
# (higher in S02), below the diagonal (higher in S01) and the total
# number of shared sites added as annotations.

lab <- combined_with_mean %>%
  filter(!is.na(consensus_prob_S01), !is.na(consensus_prob_S02)) %>%
  mutate(is_red = abs(consensus_prob_S01 - consensus_prob_S02) > 0.1) %>%
  summarise(
    sites = n(),
    above = sum(is_red & consensus_prob_S02 > consensus_prob_S01), # upper-left
    below = sum(is_red & consensus_prob_S01 > consensus_prob_S02) # lower-right
  )

ggplot(combined_with_mean) +
  geom_point(
    aes(
      x = consensus_prob_S01,
      y = consensus_prob_S02,
      color = ifelse(abs(consensus_prob_S01 - consensus_prob_S02) > 0.1, "yes", "no")
    )
  ) +
  theme_bw() +
  scale_color_manual(values = c("yes" = "red", "no" = "darkgrey")) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  annotate("text", x = 0.02, y = 0.98, hjust = 0, vjust = 1,
           label = paste0(lab$above, " sites"), color = "red", size = 5) +
  annotate("text", x = 0.98, y = 0.02, hjust = 1, vjust = 0,
           label = paste0(lab$below, " sites"), color = "red", size = 5) +
  annotate("text", x = 0.98, y = 0.98, hjust = 1, vjust = 1,
           label = paste0("n = ", lab$sites), color = "black", size = 4.5) +
  labs(
    title = "Transcriptome-wide comparison of consensus m6A modification probabilities between S01 and S02",
    x = "Consensus m6A probability in S01",
    y = "Consensus m6A probability in S02"
  ) +
  theme(legend.position = "none")
```

## Consensus plot function (any pair of conditions)

```{r}
#| label: consensus-plot-function

# Builds the annotated consensus scatter for any condition pair:
# per-site consensus probability, sites differing by > 0.1 in red,
# site counts annotated, one figure per pair.

make_consensus_plot <- function(data, cond1, cond2) {

  clean_name <- function(x) {
    case_when(
      x == "S01" ~ "01",
      TRUE ~ x
    )
  }

  cond1_label <- clean_name(cond1)
  cond2_label <- clean_name(cond2)

  consensus_data <- data %>%
    filter(condition %in% c(cond1, cond2)) %>%
    group_by(transcript_id, transcript_position, condition) %>%
    summarise(
      consensus_prob = mean(probability_modified, na.rm = TRUE),
      consensus_ratio = mean(mod_ratio, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    pivot_wider(
      names_from = condition,
      values_from = c(consensus_prob, consensus_ratio)
    )

  x_col <- paste0("consensus_prob_", cond1)
  y_col <- paste0("consensus_prob_", cond2)

  shared_sites <- consensus_data %>%
    filter(
      !is.na(.data[[x_col]]),
      !is.na(.data[[y_col]])
    ) %>%
    nrow()

  n_above <- consensus_data %>%
    filter(!is.na(.data[[x_col]]), !is.na(.data[[y_col]]),
           abs(.data[[x_col]] - .data[[y_col]]) > 0.1,
           .data[[y_col]] > .data[[x_col]]) %>%
    nrow()

  n_below <- consensus_data %>%
    filter(!is.na(.data[[x_col]]), !is.na(.data[[y_col]]),
           abs(.data[[x_col]] - .data[[y_col]]) > 0.1,
           .data[[x_col]] > .data[[y_col]]) %>%
    nrow()

  ggplot(consensus_data) +
    geom_point(
      aes(
        x = .data[[x_col]],
        y = .data[[y_col]],
        color = ifelse(
          abs(.data[[x_col]] - .data[[y_col]]) > 0.1,
          "yes",
          "no"
        )
      ),
      alpha = 0.6,
      size = 1
    ) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed",
      linewidth = 1.2
    ) +
    scale_color_manual(
      values = c("yes" = "red", "no" = "darkgrey")
    ) +
    annotate("text", x = 0, y = 1, hjust = 0, vjust = 1,
             label = paste0(n_above, " sites"), color = "red", size = 6) +
    annotate("text", x = 1, y = 0, hjust = 1, vjust = 0,
             label = paste0(n_below, " sites"), color = "red", size = 6) +
    annotate("text", x = 1, y = 1, hjust = 1, vjust = 1,
             label = paste0("n = ", shared_sites), color = "black", size = 5) +
    coord_fixed(ratio = 1) +
    theme_bw(base_size = 24) +
    labs(
      title = paste0(
        "Consensus m6A probability
",
        cond1_label, " vs ", cond2_label
      ),
      x = cond1_label,
      y = cond2_label
    ) +
    theme(
      legend.position = "none",
      plot.title = element_text(
        face = "bold",
        hjust = 0.5,
        size = 28
      ),
      axis.title.x = element_text(
        size = 30,
        margin = margin(t = 20)
      ),

      axis.title.y = element_text(
        size = 30,
        margin = margin(t = 20)
      ),

      axis.text.x = element_text(
        size = 20
      ),

      axis.text.y = element_text(
        size = 20
      ),
      plot.margin = margin(15, 25, 15, 25)
    )
}
```

## Print all pairwise consensus plots

```{r}
#| label: consensus-print-all

conditions <- unique(data_site_proba_long$condition)

combinations <- t(combn(conditions, 2))

for (i in seq_len(nrow(combinations))) {

  cond1 <- combinations[i, 1]
  cond2 <- combinations[i, 2]

  cat("

###", cond1, "vs", cond2, "

")

  print(
    make_consensus_plot(
      data = data_site_proba_long,
      cond1 = cond1,
      cond2 = cond2
    )
  )
}
```

## Save all pairwise consensus plots

```{r}
#| label: consensus-save-all

dir.create("Consensus_comparison", showWarnings = FALSE)

consensus_dir <- file.path(getwd(), "Consensus_comparison")

conditions <- unique(data_site_proba_long$condition)
combinations <- t(combn(conditions, 2))

for (i in seq_len(nrow(combinations))) {

  cond1 <- combinations[i, 1]
  cond2 <- combinations[i, 2]

  p <- make_consensus_plot(
    data = data_site_proba_long,
    cond1 = cond1,
    cond2 = cond2
  )

  print(p)

  ggsave(
    filename = file.path(
      consensus_dir,
      paste0("Consensus_", cond1, "_vs_", cond2, ".png")
    ),
    plot = p,
    width = 9,
    height = 8,
    dpi = 300,
    limitsize = FALSE
  )
}
```
