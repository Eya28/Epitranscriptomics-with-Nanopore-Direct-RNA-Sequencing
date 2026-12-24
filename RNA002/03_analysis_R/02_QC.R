# QC: Distribution across samples

## Replicate comparison for one sample: S01

```{r}
#| label: qc-s01

S01_data <- data_site_proba_long %>%
  filter(condition == "S01")


p1 <- ggplot(S01_data,
             aes(x = replicate,
                 y = probability_modified,
                 fill = replicate)) +

  geom_violin(trim = FALSE) +

  theme_bw() +

  labs(
    title = "Probability modified",
    x = NULL,
    y = "Modification probability"
  )

p2 <- ggplot(S01_data,
             aes(x = replicate,
                 y = mod_ratio,
                 fill = replicate)) +

  geom_violin(trim = FALSE) +

  theme_bw() +

  labs(
    title = "Modification ratio",
    x = NULL,
    y = "mod_ratio"
  )

p3 <- ggplot(S01_data,
             aes(x = replicate,
                 y = n_reads,
                 fill = replicate)) +

  geom_violin(trim = FALSE) +

  theme_bw() +

  labs(
    title = "Number of reads",
    x = NULL,
    y = "n_reads"
  )


(S01_final <- (S01_final <- (p1 + p2 + p3) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")) +

  plot_annotation(
    title = "Replicate comparison for S01",
    theme = theme(
      plot.title = element_text(face = "bold")
    )))

```

## Replicate comparison for all samples

```{r}
#| label: qc-all-samples

make_replicate_plot <- function(data, condition_name){

  df <- data %>%
    filter(condition == condition_name)

  p1 <- ggplot(df,
               aes(x = replicate,
                   y = probability_modified,
                   fill = replicate)) +

    geom_violin() +
    scale_y_continuous(limits = c(0, NA))+
    theme_bw() +

    labs(
      title = "Probability modified",
      x = NULL,
      y = "Modification probability"
    )

  p2 <- ggplot(df,
               aes(x = replicate,
                   y = mod_ratio,
                   fill = replicate)) +

    geom_violin() +
    scale_y_continuous(limits = c(0, NA))+
    theme_bw() +

    labs(
      title = "Modification ratio",
      x = NULL,
      y = "mod_ratio"
    )

  p3 <- ggplot(df,
               aes(x = replicate,
                   y = n_reads,
                   fill = replicate)) +

    geom_violin() +
    scale_y_continuous(limits = c(0, NA))+
    theme_bw() +

    labs(
      title = "Number of reads",
      x = NULL,
      y = "n_reads"
    )

  final_plot <- (p1 + p2 + p3) +
    plot_layout(guides = "collect") &
    theme(legend.position = "right")

  final_plot +
    plot_annotation(
      title = paste("Replicate comparison for", condition_name),
      theme = theme(
        plot.title = element_text(
          face = "bold",
          size = 16
        )
      )
    )
}


(plots <- lapply(
  unique(data_site_proba_long$condition),
  function(x) make_replicate_plot(data_site_proba_long, x)
))

dir.create("QC", showWarnings = FALSE)
qc_dir <- file.path(getwd(), "QC")
qc_dir

conditions <- unique(data_site_proba_long$condition)

for(i in seq_along(plots)){

  ggsave(
    filename = file.path(
      qc_dir,
      paste0("Replicate_comparison_", conditions[i], ".png")
    ),
    plot = plots[[i]],
    width = 12,
    height = 6,
    dpi = 300
  )

}
```
