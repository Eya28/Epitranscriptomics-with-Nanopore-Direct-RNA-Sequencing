# Metatranscript distribution of predicted m6A sites

## Transcript annotation: UTR and CDS lengths (EnsDb.Hsapiens.v86)

```{r}
#| label: metatranscript-annotation

# Transcript lengths and region sizes from EnsDb; positions of predicted
# sites are then normalised to a metatranscript coordinate:
# 0-1 = 5' UTR, 1-2 = CDS, 2-3 = 3' UTR.

library(ensembldb)
library(GenomicFeatures)
library(EnsDb.Hsapiens.v86)


edb <- EnsDb.Hsapiens.v86
cds_tx <- cdsBy(edb, by = "tx")

tx_lens <- transcriptLengths(edb, with.utr5_len = TRUE,
                             with.utr3_len = TRUE) %>%
  as_tibble()


regions <- tx_lens %>%
  rename(transcript_id = tx_name) %>%
  mutate(
    cds_len = tx_len - utr5_len - utr3_len # derive CDS length
  ) %>%
  dplyr::select(transcript_id, utr5_len, cds_len, utr3_len) %>%
  mutate(across(c(utr5_len, cds_len, utr3_len),
                ~ ifelse(is.na(.x) | .x < 0, 0, .x)))

normalize_position <- function(pos, utr5, cds, utr3) {
  cds_start <- utr5
  utr3_start <- utr5 + cds
  if (pos < cds_start & utr5 > 0) return(pos / utr5)
  if (pos < utr3_start & cds > 0) return(1 + (pos - cds_start) / cds)
  if (utr3 > 0) return(2 + (pos - utr3_start) / utr3)
  return(NA_real_)
}

sites_norm <- data_site_proba_long %>%
  inner_join(regions, by = "transcript_id") %>%
  rowwise() %>%
  mutate(
    meta_pos = normalize_position(
      pos = transcript_position,
      utr5 = utr5_len,
      cds = cds_len,
      utr3 = utr3_len
    )
  ) %>%
  ungroup() %>%
  dplyr::filter(!is.na(meta_pos), meta_pos >= 0, meta_pos <= 3)
```

## Metatranscript density for S01 (single-sample version)

```{r}
#| label: metatranscript-s01

# Density of predicted m6A sites (mod_ratio > 0.5) along the
# normalised transcript for S01, with UTR/CDS segments annotated.

S01_meta <- sites_norm %>%
  dplyr::filter(mod_ratio > 0.5, condition == "S01")


(ggplot(
  S01_meta,
  aes(x = meta_pos)
) +

  geom_density(
    color = "#1F77B4",
    fill = "#1F77B4",
    alpha = 0.2,
    linewidth = 1
  ) +

  geom_vline(
    xintercept = c(1, 2),
    linetype = "dashed",
    color = "grey50"
  ) +

  annotate(
    "segment",
    x = 0, xend = 1,
    y = -0.03, yend = -0.03
  ) +
  annotate(
    "segment",
    x = 1, xend = 2,
    y = -0.03, yend = -0.03
  ) +

  annotate(
    "segment",
    x = 2, xend = 3,
    y = -0.03, yend = -0.03
  ) +

  annotate(
    "text",
    x = 0.5,
    y = -0.06,
    label = "5' UTR",
    size = 10
  ) +

  annotate(
    "text",
    x = 1.5,
    y = -0.06,
    label = "CDS",
    size = 10
  ) +

  annotate(
    "text",
    x = 2.5,
    y = -0.06,
    label = "3' UTR",
    size = 10
  ) +

  scale_x_continuous(
    limits = c(0, 3),
    breaks = NULL
  ) +

  labs(
    title = "Metatranscript distribution of predicted m6A sites in S01",
    x = NULL,
    y = "Density of predicted m6A sites"
  ) +

  coord_cartesian(clip = "off") +

  theme_bw(base_size = 30) +

  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 40
    ),
    axis.title.y = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    plot.margin = margin(
      t = 10,
      r = 10,
      b = 30,
      l = 10
    )
  ))
```

## Metatranscript density per condition and overlay (final figures)

```{r}
#| label: metatranscript-final

# Per-condition density panels (one panel per condition, with site counts)
# plus a colour-coded overlay of all conditions; both saved as PDF.
# NOTE: sample_colors must contain one entry per condition code —
# conditions missing from it are dropped from the overlay with a warning.

sample_colors <- c(
  "S01" = "#2E86AB",
  "S02" = "#A23B72",
  "S03" = "#F18F01",
  "S04" = "#C73E1D",
  "S05" = "#3B1F2B")

#Base plot function (one sample)
make_meta_plot <- function(data, sample_name, color, show_y_label = TRUE) {

  n_sites <- nrow(data)

  ggplot(data, aes(x = meta_pos)) +

    annotate("rect", xmin = 0, xmax = 1, ymin = -Inf, ymax = Inf,
             fill = "#F0F4F8", alpha = 0.5) +
    annotate("rect", xmin = 1, xmax = 2, ymin = -Inf, ymax = Inf,
             fill = "#FFFFFF", alpha = 0.5) +
    annotate("rect", xmin = 2, xmax = 3, ymin = -Inf, ymax = Inf,
             fill = "#F0F4F8", alpha = 0.5) +

    geom_density(
      color = color,
      fill = color,
      alpha = 0.2,
      linewidth = 1
    ) +

    geom_vline(xintercept = c(1, 2),
               linetype = "dashed", color = "grey50", linewidth = 0.5) +

    annotate("segment", x = 0, xend = 1, y = -Inf, yend = -Inf,
             arrow = arrow(ends = "both", length = unit(0.1, "cm")),
             color = "grey30") +
    annotate("segment", x = 1, xend = 2, y = -Inf, yend = -Inf,
             arrow = arrow(ends = "both", length = unit(0.1, "cm")),
             color = "grey30") +
    annotate("segment", x = 2, xend = 3, y = -Inf, yend = -Inf,
             arrow = arrow(ends = "both", length = unit(0.1, "cm")),
             color = "grey30") +
    annotate("text", x = 0.5, y = -Inf, label = "5' UTR",
             vjust = 2.5, size = 3.5, color = "grey30") +
    annotate("text", x = 1.5, y = -Inf, label = "CDS",
             vjust = 2.5, size = 3.5, color = "grey30") +
    annotate("text", x = 2.5, y = -Inf, label = "3' UTR",
             vjust = 2.5, size = 3.5, color = "grey30") +

    # n sites annotation
    annotate("text", x = 0.05, y = Inf,
             label = paste0("n = ", scales::comma(n_sites), " sites"),
             hjust = 0, vjust = 1.5, size = 3.2, color = "grey30") +

    scale_x_continuous(limits = c(0, 3), breaks = NULL, expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.1))) +

    labs(
      title = gsub("S01_", "", sample_name), # clean title
      x = NULL,
      y = ""
    ) +

    coord_cartesian(clip = "off") +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5,
                                color = color, size = 13),
      plot.margin = margin(t = 10, r = 10, b = 25, l = 10),
      panel.grid = element_blank(),
      panel.border = element_rect(color = "grey70"),
      axis.ticks.x = element_blank()
    )
}

individual_plots <- lapply(names(sample_colors), function(s) {
  dat <- sites_norm %>% dplyr::filter(condition == s, mod_ratio > 0.5)
  color <- sample_colors[s]
  make_meta_plot(dat, s, color)})

names(individual_plots) <- names(sample_colors)

overlay_plot <- ggplot(sites_norm %>%
                         dplyr::filter(mod_ratio > 0.5),
                       aes(x = meta_pos,
                           color = condition,
                           fill = condition)) +

  annotate("rect", xmin = 0, xmax = 1, ymin = -Inf, ymax = Inf,
           fill = "#F0F4F8", alpha = 0.4) +
  annotate("rect", xmin = 2, xmax = 3, ymin = -Inf, ymax = Inf,
           fill = "#F0F4F8", alpha = 0.4) +

  geom_density(alpha = 0.1, linewidth = 0.9) +

  geom_vline(xintercept = c(1, 2),
             linetype = "dashed", color = "grey50", linewidth = 0.5) +

  annotate("text", x = 0.5, y = -Inf, label = "5' UTR",
           vjust = 2.5, size = 6, color = "grey30") +
  annotate("text", x = 1.5, y = -Inf, label = "CDS",
           vjust = 2.5, size = 6, color = "grey30") +
  annotate("text", x = 2.5, y = -Inf, label = "3' UTR",
           vjust = 2.5, size = 6, color = "grey30") +

  scale_color_manual(
    values = sample_colors
  ) +
  scale_fill_manual(
    values = sample_colors
  ) +
  scale_x_continuous(limits = c(0, 3), breaks = NULL, expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.1))) +

  labs(
    title = "Metatranscript distribution of predicted m6A sites",
    x = NULL,
    y = "Density of predicted m6A sites",
    color = "Sample",
    fill = "Sample"
  ) +

  coord_cartesian(clip = "off") +
  theme_bw(base_size = 22) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.margin = margin(t = 10, r = 10, b = 25, l = 10),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "grey70"),
    axis.ticks.x = element_blank(),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    legend.key.width = unit(1.5, "cm")
  )

wrap_plots(individual_plots, ncol = 3) +
  plot_annotation(
    title = "Metatranscript distribution of predicted m6A sites per sample (mod_ratio > 0.5)",
    theme = theme(plot.title = element_text(face = "bold", hjust = 0.5))
  )

overlay_plot


ggsave("metatranscript_individual.pdf",
       wrap_plots(individual_plots, ncol = 3),
       width = 14, height = 9)

# Overlay
ggsave("metatranscript_overlay.pdf",
       overlay_plot,
       width = 8, height = 5)
```
