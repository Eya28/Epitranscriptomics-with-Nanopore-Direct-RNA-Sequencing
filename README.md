# Nanopore Direct RNA Sequencing & Epitranscriptomics Analysis

## Overview

This repository contains bioinformatics workflows and downstream analysis scripts developed as part of my Master's thesis research in Molecular and Computational Biomedicine.

The project focuses on the computational analysis of Oxford Nanopore Technologies (ONT) direct RNA sequencing data for the detection, quantification and differential analysis of RNA modifications, and their integration with gene expression.

Two ONT direct RNA sequencing chemistries were investigated: **RNA002 (MinION)** and **RNA004 (PromethION)**. The workflows cover sequence processing, transcript quantification, RNA modification detection, differential modification analysis, differential gene expression, enrichment analysis and downstream biological interpretation.

While the RNA002 workflow focuses on m6A detection using m6Anet, the RNA004 workflow extends the analysis to multiple RNA modifications using Dorado and modkit.

## Project Scope

The computational workflows are organised around three main components:

1. **RNA002 processing and m6A analysis:** Reprocessing of existing basecalled sequencing data, transcriptome alignment, transcript quantification and signal-level m6A detection.
2. **RNA004 processing and multi-modification analysis:** Processing of raw POD5 signal data, simultaneous basecalling and modification calling, transcriptome alignment, and differential analysis of eight RNA modification types.
3. **Integrated transcriptomic and epitranscriptomic analysis:** Differential gene expression, pathway enrichment and integration of RNA modification changes with gene expression.

## Supported RNA Modifications

The RNA004 workflow supports the detection and analysis of the following modifications through ONT RNA modification models and modkit:

| Modification | Description |
|---|---|
| m6A | N6-methyladenosine |
| m5C | 5-methylcytosine |
| 2′-O-methyl A | 2′-O-methyladenosine |
| 2′-O-methyl C | 2′-O-methylcytidine |
| 2′-O-methyl G | 2′-O-methylguanosine |
| 2′-O-methyl U | 2′-O-methyluridine |
| Inosine | Inosine |
| Pseudouridine (Ψ) | Pseudouridine |

A separate DRACH-context m6A workflow is also implemented for more targeted analysis of m6A sites.

## Repository Structure

```text
nanopore-direct-rna-seq-analysis/
│
├── RNA002/
│   ├── 01_basecalling_alignment/
│   ├── 02_modification_detection/
│   └── 03_analysis_R/
│
├── RNA004/
│   ├── 01_basecalling_alignment/
│   │   ├── all_modifications/
│   │   └── only_DRACH/
│   │
│   ├── 02_modification_detection/
│   └── 03_downstream_R/
│
├── Gene_expression_analysis_(shared).R /
│   
└── README.md
```

## 1. RNA002: MinION Direct RNA Sequencing

The RNA002 dataset consisted of five experimental conditions with three biological replicates per condition. Existing basecalled BAM files were reprocessed to ensure consistent alignment against the GENCODE v49 transcript reference.

### Sequence-level processing

The RNA002 workflow starts from previously basecalled BAM files. To ensure consistency across samples and updated transcript annotations, reads were re-extracted and uniformly realigned against the GENCODE v49 transcript reference.

A custom Bash/SLURM workflow automates the following steps:

- BAM-to-FASTQ conversion using samtools.
- Read alignment to GENCODE v49 using minimap2 (`map-ont` preset).
- Coordinate sorting and BAM indexing.
- Alignment quality control using samtools (`quickcheck`, `flagstat` and `stats`).
- Transcript-level abundance estimation using NanoCount, including probabilistic read assignment across transcript isoforms.
- Aggregated quality-control reporting using MultiQC.

The workflow processes multiple samples automatically from a sample list, with conditional execution to skip steps when existing outputs are available.

All processing was performed in a Linux-based HPC environment using SLURM job scheduling.

### Signal-level m6A detection

- FAST5 indexing using f5c.
- Ionic-current event alignment using f5c eventalign.
- Signal feature preparation using m6Anet dataprep.
- Per-site m6A probability and modification stoichiometry inference using the pretrained m6Anet model.

### Downstream analysis

R-based analyses include:

- Biological replicate quality control.
- Consensus-site comparisons between experimental conditions.
- Metatranscript distribution of m6A sites across 5′UTR, CDS and 3′UTR regions.
- DRACH motif analysis.
- Transcript-level m6A load quantification using the Weighted Modification Ratio (WMR).
- Differential methylation comparisons and visualisation.

## 2. RNA004: PromethION Direct RNA Sequencing

The RNA004 workflow was developed for raw POD5 sequencing data generated using ONT PromethION and RNA004 chemistry.
Unlike RNA002, this workflow starts from raw signal data and includes basecalling and modification calling.

### Sequence processing and basecalling

Dorado was used for RNA004 basecalling in super-accuracy mode, with integrated transcriptome alignment and poly(A) tail estimation.

Two complementary processing strategies were implemented:

**All-modification workflow**
- Basecalling using RNA004 modification models Dorado (v1.4.0) in super-accuracy mode (model rna004_130bps_sup@v5.3.0).
- Simultaneous detection of multiple RNA modifications.
- Alignment to GENCODE v49.
- Generation of modification-aware BAM files (modBAM).
- BAM quality control and transcript quantification.

**DRACH-restricted m6A workflow**
- Dedicated basecalling using the DRACH-context m6A model.
- Poly(A) tail estimation.
- Integrated transcriptome alignment and BAM processing.

### RNA modification detection

Modification-aware BAM files were processed using modkit.

The workflow includes:

- Empirical per-base modification-calling threshold estimation using modkit modbam summary.
- Application of consistent thresholds across samples.
- Per-site modification frequency estimation using modkit pileup.
- Generation of bedMethyl files for individual modification types.
- Extraction of coverage and modification-count tables for downstream statistical analysis.

### Differential modification analysis

Differential RNA modification analysis was performed using DSS (Dispersion Shrinkage for Sequencing).

The workflow supports:
- Per-site differential modification analysis.
- Beta-binomial modelling of modification counts and coverage.
- Empirical-Bayes dispersion shrinkage.
- Wald testing and Benjamini–Hochberg multiple-testing correction.
- Differentially modified site identification.
- Separate analyses for each modification type and experimental contrast.

Eight modification types were analysed independently across six two-group comparisons, resulting in 48 differential modification analyses.

### Downstream visualisation and interpretation

R scripts were developed for:

- PCA-based quality control of modification profiles.
- Global and DRACH-restricted m6A modification-fraction visualisation.
- Consensus modification comparisons between conditions.
- Metatranscript distribution analysis.
- Differentially modified site heatmaps.
- Integration of differential modification and gene expression results.

## 3. Shared Gene Expression Analysis

A shared Quarto/R workflow was developed to analyse gene expression in both RNA002 and RNA004 datasets.

Starting from NanoCount transcript-level count tables, the workflow includes:

- Transcript- and gene-level count matrix generation.
- Differential expression analysis using DESeq2.
- Gene-level count aggregation.
- Experimental contrast analysis.
- PCA and heatmap visualisation.
- Volcano plots and differential expression result tables.

Differential expression results were also used for downstream pathway enrichment analysis, including Gene Set Enrichment Analysis (GSEA) and ORA (Over-Representation Analysis). 

## 4. Integration of Epitranscriptomic and Transcriptomic Data

An additional analysis workflow integrates differential RNA modification and differential gene expression results.

For selected experimental contrasts, changes in m6A modification rates were compared with gene and transcript expression changes.

This enabled the classification of genes and transcripts according to their differential modification and expression patterns, providing a framework for investigating relationships between epitranscriptomic regulation and gene expression.

## 5. Nextflow Version of the RNA004 Workflow

A Nextflow port of the RNA004 processing scripts is available in [`nextflow/`](nextflow/). It covers basecalling, BAM sorting and QC, transcript quantification, modkit pileup and DSS analysis. The original Bash/SLURM scripts are unchanged.


## Tools and Technologies

| Category | Tools |
|---|---|
| Sequencing technology | Oxford Nanopore Technologies (MinION, PromethION) |
| Basecalling | Dorado (v1.4.0) in super-accuracy mode (rna004_130bps_sup@v5.3.0) |
| Read processing | samtools |
| Alignment | minimap2 |
| Transcript quantification | NanoCount |
| Signal-level m6A detection | f5c, m6Anet |
| Multi-modification detection | Dorado, modkit |
| Differential modification | DSS |
| Differential expression | DESeq2 |
| Pathway enrichment | ReactomePA, KEGG pathways, GO Biological Process,MSigDB Hallmark  |
| Programming | R, Bash |
| Reporting | Quarto |
| Computing | Linux, HPC, SLURM |

## Computational Environment

The workflows were implemented in a Linux-based high-performance computing environment, using SLURM for job scheduling and resource management.

The repository documents the computational scripts, processing steps and downstream analyses developed for the project.

## Data Availability

Raw sequencing data, patient-derived data and confidential research materials are not included in this repository.

The repository is intended to document the computational workflows and analysis approaches. Reproduction of the analyses requires the corresponding input datasets, reference files and software dependencies.

##note: 
These workflows were developed as part of a Master's thesis and are shared in the spirit of open science. They may contain bugs or suboptimal design choices so feedback and corrections are welcome via GitHub issues.


