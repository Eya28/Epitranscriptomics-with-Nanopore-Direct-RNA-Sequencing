# RNA002 alignment & transcript quantification pipeline (SLURM)

Per sample (read from a two-column bam_list.txt: sample_ID<TAB>bam_path):
 1. BAM -> FASTQ (samtools fastq)
 2. Alignment to the GENCODE v49 transcriptome reference (minimap2 map-ont)
 3. BAM sorting (samtools sort) and indexing (samtools index)
 4. QC: quickcheck, read counts, flagstat, samtools stats
 5. Transcript quantification (NanoCount)
Finishes with a MultiQC report over the whole run.

Requirements:
conda envs: m6anet_env (minimap2, samtools, NanoCount), qc_plot (MultiQC)
