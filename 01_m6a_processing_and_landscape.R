---
title: "Direct RNA sequencing (RNA002): data processing and m6A modification landscape"
format:
  html:
    toc: true
    toc-depth: 2
    code-fold: true
editor: visual
---


This notebook processes direct RNA sequencing data (ONT RNA002) and characterises the m6A modification landscape across conditions. Input: data.site_proba.csv files produced by m6Anet / m6AnetAnalyzer (github.com/hannalee809/m6AnetAnalyzer). Sections: (1) data import and cleaning, (2) per-site modification probability distributions, (3) metatranscript distribution, (4) DRACH motif analysis, (5) differential modification using the Weighted Modification Ratio (WMR) workflow.
Sample identities are coded S01–S15


# Setup

```{r}
#| label: setup

# Packages used throughout the notebook
library(dplyr)
library(ggplot2)
library(ggpubr)
library(stringr)
library(tidyr)
library(readxl)
library(ggrepel)
library(limma)
library(DT)
library(Biobase)
library(patchwork)
library(tidyverse)
library(pheatmap)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(GenomicFeatures)
library(GenomicRanges)
library(IRanges)
library(S4Vectors)
library(txdbmaker)
library(magrittr)
library(kableExtra)
library(RColorBrewer)
library(ggvenn)
library(clusterProfiler)
library(ggbeeswarm)
library(biomaRt)
library(Glimma)
library(tibble)
library(htmlwidgets)
library(devtools)
library(m6AnetAnalyzer)

# avoid confusion between dplyr::filter and stats::filter (loaded via tidyverse)
filter <- dplyr::filter
```

# Data import and cleaning

```{r}
#| label: sample-metadata

# Path to the directory containing one folder per sample (set to your own m6Anet output)
base_root <- "/path/to/output"

# Sample codes and their input file paths (sample IDs are anonymous)
samples <- c(
  "S01", "S02", "S03",
  "S04", "S05", "S06",
  "S07", "S08", "S09",
  "S10", "S11", "S12",
  "S13", "S14", "S15"
)

# Build the sample table: condition and replicate are extracted from the sample code
sample_info <- tibble(sample = samples) %>%
  mutate(
    condition = str_remove(sample, "_REP[0-9]+$"),
    replicate = str_extract(sample, "REP[0-9]+"),
    file = file.path(base_root, sample, "m6anet", "inference", "data.site_proba.csv")
  )

print(sample_info)
```

```{r}
#| label: import-sites

# Reader for one m6Anet data.site_proba.csv: handles ; or , separators,
# splits the transcript_info column into transcript/gene identifiers,
# and strips Ensembl version suffixes (e.g. ENST00000xxxxx.12 -> ENST00000xxxxx)
read_m6anet_site_file <- function(file, sample, condition, replicate) {

  first_line <- readLines(file, n = 1)
  sep <- ifelse(grepl(";", first_line), ";", ",")
  dec <- ifelse(sep == ";", ",", ".")

  df <- read.csv(file, sep = sep, header = TRUE, quote = "", dec = dec)

  colnames(df)[1] <- "transcript_info"

  df %>%
    separate_wider_delim(
      cols = "transcript_info",
      delim = "|",
      names = c(
        "transcript_id",
        "ens_gene_id",
        "OTT_gene_id",
        "OTT_tr_id",
        "gene_name_id",
        "gene_name",
        "gene_id",
        "gene_type",
        "else"
      ),
      too_few = "align_start",
      too_many = "drop"
    ) %>%
    dplyr::select(-`else`) %>%
    mutate(
      across(
        c(transcript_id, ens_gene_id, OTT_gene_id, OTT_tr_id),
        ~ gsub("\\.[0-9]+$", "", .)
      ),
      sample = sample,
      condition = condition,
      replicate = replicate
    )
}

# Read all samples and stack them into one long table:
# one row per transcript position per sample (the backbone table for all analyses)
data_site_proba_long <- purrr::pmap_dfr(
  list(
    sample = sample_info[[1]],
    condition = sample_info[[2]],
    replicate = sample_info[[3]],
    file = sample_info[[4]]
  ),
  ~ read_m6anet_site_file(
    file = ..4,
    sample = ..1,
    condition = ..2,
    replicate = ..3
  ))
```

```{r}
#| label: import-example-one-sample
#| include: false

# Example on a single sample (S01): same processing as read_m6anet_site_file,
# kept as a step-by-step illustration of the parsing logic
data.site_proba <- read.csv("/path/to/S01/m6anet/inference/data.site_proba.csv", sep = ";")

data.site_proba2 <- data.site_proba %>%
  separate_wider_delim(
    transcript_id,
    delim = "|",
    names = c(
      "transcript_id",
      "ens_gene_id",
      "OTT_gene_id",
      "OTT_tr_id",
      "gene_name_id",
      "gene_name",
      "gene_id",
      "gene_type",
      "else"
    )
  )

data.site_proba2 <- data.site_proba2 %>%
  mutate(
    across(
      c(transcript_id, ens_gene_id, OTT_gene_id, OTT_tr_id),
      ~ gsub("\\.[0-9]+$", "", .)
    )
  )
```
