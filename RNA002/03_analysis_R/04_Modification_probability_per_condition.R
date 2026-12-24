# Modification probability per condition

## Mean m6A modification probability per condition (with replicate distribution)

```{r}
#| label: probability-modifications

# Per condition: bar of the mean modification probability (mean across
# replicates of per-replicate means), SE error bars, and the replicate-level
# means shown as violin + beeswarm. Dashed line = S01 reference level.

condition_order <- c(
  "S01",
  "S02"  # TODO: list ALL your condition codes here
)


clean_labels <- c(
  "S01" = "01",
  "S02" = "02"  # TODO: one entry per condition code (left side = code, right side = axis label)
)


prob_summary <- data_site_proba_long %>%
  group_by(condition, replicate) %>%
  summarise(mean_prob_rep = mean(probability_modified, na.rm = TRUE), .groups = "drop") %>%
  group_by(condition) %>%
  summarise(
    mean_prob = mean(mean_prob_rep, na.rm = TRUE),
    sd_prob = sd(mean_prob_rep, na.rm = TRUE),
    se_prob = sd_prob / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(condition = factor(condition, levels = condition_order))

rep_data <- data_site_proba_long %>%
  group_by(condition, replicate) %>%
  summarise(mean_prob_rep = mean(probability_modified, na.rm = TRUE), .groups = "drop") %>%
  mutate(condition = factor(condition, levels = condition_order))

n_conds <- length(condition_order)
cond_colors <- setNames(
  colorRampPalette(c("#2E86AB", "#A23B72", "#F18F01", "#C73E1D", "#3B1F2B"))(n_conds),
  condition_order
)



S01_mean <- prob_summary %>%
  filter(condition == "S01") %>%
  pull(mean_prob)

Probability_modif <- ggplot(prob_summary, aes(x = condition, fill = condition, color = condition)) +

  geom_violin(
    data = rep_data,
    aes(y = mean_prob_rep),
    alpha = 0.2,
    width = 0.6,
    linewidth = 0.4
  ) +

  geom_col(
    aes(y = mean_prob),
    alpha = 0.6,
    width = 0.5
  ) +

  geom_errorbar(
    aes(ymin = mean_prob - se_prob, ymax = mean_prob + se_prob),
    width = 0.15,
    linewidth = 1,
    color = "black"
  ) +

  geom_beeswarm(
    data = rep_data,
    aes(y = mean_prob_rep),
    size = 4,
    cex = 2.5,
    color = "black",
    alpha = 0.3
  ) +

  # S01 reference line
  geom_hline(
    yintercept = S01_mean,
    linetype = "dashed",
    color = cond_colors["S01"],
    linewidth = 1.2,
    alpha = 0.7
  ) +

  scale_fill_manual(values = cond_colors) +
  scale_color_manual(values = cond_colors) +
  scale_x_discrete(labels = clean_labels) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +

  labs(
    title = "Mean m6A modification probability",
    x = NULL,
    y = "Mean probability"
  ) +

  theme_bw() +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", hjust = 0.5, size = 40),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 40),
    axis.text.y = element_text(hjust = 1, size = 30),
    axis.title.y = element_text(size = 40, margin = margin(r = 15)),
    axis.title.x = element_text(size = 30, margin = margin(t = 15)),
    panel.grid.major.x = element_blank(),
    plot.margin = margin(15, 25, 15, 25))
Probability_modif


ggsave(
  filename = "Probability_modifications.png",
  plot = Probability_modif,
  width = 14,
  height = 9,
  dpi = 300
)
```
