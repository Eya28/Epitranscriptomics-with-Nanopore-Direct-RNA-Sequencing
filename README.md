# Epitranscriptomics-with-Nanopore-Direct-RNA-Sequencing

# Nanopore-Based RNA Modification Analysis

## Overview

This repository contains the bioinformatics workflows and downstream analysis scripts developed as part of my Master's thesis research in molecular and computational biomedicine.

The project focuses on the detection, quantification and differential analysis of RNA modifications using Oxford Nanopore Technologies (ONT) direct RNA sequencing data, with an emphasis on m6A methylation analysis and its integration with gene expression.

Two Nanopore sequencing chemistries were investigated: RNA002 and RNA004. The workflows cover raw signal processing, read alignment, transcript quantification, RNA modification detection, differential analysis and downstream biological interpretation.

## Project Workflow

The analysis is organised into three main components:

1. **RNA002 processing:** Basecalling, transcriptome alignment, transcript quantification and m6A detection using f5c and m6Anet.
2. **RNA004 processing:** Basecalling with Dorado, read alignment, RNA modification detection using modkit, and differential modification analysis.
3. **Integrated downstream analysis:** Differential gene expression analysis using DESeq2 and integration of gene expression and RNA modification results.

## Repository Structure

```text
RNA002/
├── 01_basecalling_alignment/
├── 02_modification_detection/
└── 03_downstream_R/

RNA004/
├── 01_basecalling_alignment/
│   ├── all_modifications/
│   └── only_DRACH/
├── 02_modification_detection/
└── 03_downstream_R/

shared/
└── gene_expression_analysis_DESeq.qmd
```

### RNA002

The RNA002 workflow includes:

- Basecalling and alignment to the GENCODE v49 transcriptome using minimap2.
- Transcript quantification using NanoCount.
- m6A detection using f5c and m6Anet.
- Downstream analysis in R, including replicate quality control, consensus-site comparison, metatranscript distribution, DRACH motif analysis and differential methylation.

### RNA004

The RNA004 workflow includes two processing strategies:

- **All modifications:** Dorado basecalling using RNA modification models, followed by alignment, BAM quality control and transcript quantification.
- **DRACH-restricted m6A:** Basecalling with an m6A DRACH-specific model, poly(A) estimation and integrated alignment.

RNA modification detection and differential analysis include:

- Per-base modification threshold estimation using modkit.
- Modification calling and generation of bedMethyl files.
- Preparation of input tables for differential analysis with DSS.
- Differential modification analysis at site and transcript levels.
- Quality control, visualisation, metagene analysis, heatmaps and integration with gene expression.

### Shared Gene Expression Analysis

The shared Quarto notebook performs differential gene expression analysis for both RNA002 and RNA004 datasets using DESeq2.

It starts from NanoCount transcript-level count tables and generates transcript- and gene-level count matrices. Differential expression analyses are performed across the experimental contrasts, producing PCA plots, heatmaps, volcano plots and result tables.

## Main Tools and Technologies

- **Sequencing:** Oxford Nanopore Technologies (RNA002 and RNA004)
- **Basecalling:** Guppy and Dorado
- **Alignment:** minimap2
- **Transcript quantification:** NanoCount
- **RNA modification detection:** f5c, m6Anet and modkit
- **Differential modification analysis:** DSS
- **Differential gene expression:** DESeq2
- **Programming and analysis:** R, Quarto, Bash
- **Computing environment:** Linux, HPC and SLURM

## Computational Environment

The workflows were executed in a Linux-based high-performance computing (HPC) environment using SLURM for job scheduling.

The repository includes the scripts used to organise and execute the different processing and analysis steps.

Software versions and parameters are specified in the relevant scripts where applicable.

## Notes

This repository documents the computational workflows and analysis scripts developed during my Master's thesis research. It does not contain raw sequencing data or patient-derived data.

