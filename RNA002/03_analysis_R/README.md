These scripts take the per-site modification probabilities produced in 02_modification_detection and cover the full analysis workflow, from processing and quality control to differential testing. Scripts are numbered in run order:

- 01_m6a_processing_and_landscape.R — processing of modification calls and overview of the m6A landscape
- 02_QC.R — quality control of modification data per sample and condition
- 03_Consensus_comparison.R — comparison of consensus modification sites between conditions
- 04_Modification_probability_per_condition.R — modification probability summaries per condition
- 05_Metatranscript_distribution.R — metatranscript profiles across transcript regions (5'UTR / CDS / 3'UTR)
- 06_DRACH_comparison.R — analysis of m6A at DRACH motifs
- 07_Differential_m6A_modification.R — differential modification testing between conditions
- 08_Gene_biotype_composition.R — composition of modified sites by gene biotype
  
Samples are referred to only by generic codes (S01–S05); input and output directories are set at the top of each script.
