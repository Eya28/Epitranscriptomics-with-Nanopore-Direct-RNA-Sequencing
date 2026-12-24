# Gene biotype composition

## Proportion of detected genes by biotype

```{r}
#| label: gene-biotype

# Bar chart of the proportion of genes per biotype in the gene-level table,
# with counts and percentages annotated.

plot_df <- gene_level |>
  dplyr::count(gene_type, name = "n") |>
  dplyr::mutate(prop = n / sum(n),
                gene_type = forcats::fct_reorder(gene_type, n))

p_gene <- ggplot(plot_df, aes(x = prop, y = gene_type)) +
  geom_col(fill = "#0279EE") +
  geom_text(aes(label = sprintf("%d (%.1f%%)", n, 100 * prop)),
            hjust = -0.05, size = 5) +
  scale_x_continuous(
    labels = scales::percent,
    expand = expansion(mult = c(0, 0.20))
  ) +
  labs(
    x = "Proportion of genes",
    y = NULL,
    title = "Gene biotype composition"
  ) +
  theme_minimal(base_size = 16) +
  theme(
    text = element_text(family = "Liberation Sans"),
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 12),
    axis.text.x = element_text(size = 12),
    plot.title = element_text(size = 18, face = "bold")
  )

ggsave(
  "gene_biotype.png",
  p_gene,
  width = 10,
  height = 6,
  dpi = 300
)
```
