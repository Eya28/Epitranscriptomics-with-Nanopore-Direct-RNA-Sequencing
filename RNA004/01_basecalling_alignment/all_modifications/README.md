# RNA004 basecalling with Dorado: all modification models (SLURM, GPU)

Basecalls each POD5 directory listed in a list file (one path per line), extracting the sample name from the path, with:
 - model rna004_130bps_sup@v5.3.0
 - modified-base models: 2OmeG, inosine+m6A+2OmeA, m5C+2OmeC, pseU+2OmeU
 - poly(A) estimation
- minimap2 preset passed through (-x map-ont -N 10 -k 14) for transcriptome alignment in the same pass

Output: one BAM + Dorado log per sample in dir_bam.

Requirements:
conda env: m6anet_env (Dorado binary called by absolute path)



# RNA004 post-alignment processing: sort, QC, NanoCount, MultiQC (SLURM)

For each sample from a two-column bam_list.txt (sample_ID<TAB>bam_path):
1. Sort and index the Dorado BAM (samtools sort / index)
2. QC: quickcheck, read counts, flagstat, samtools stats
3. Transcript quantification with NanoCount (tx_counts.tsv + aligned_reads_selected.bam)
4. MultiQC report over the whole run



Requirements:
conda envs: m6anet_env (samtools, NanoCount), qc_plot (MultiQC)


