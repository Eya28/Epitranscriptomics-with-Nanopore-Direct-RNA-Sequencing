# RNA004 basecalling with Dorado: DRACH-restricted m6A model (SLURM, GPU)

Basecalls each POD5 directory listed in a list file (one path per line), sample name extracted from the path, with:
  - model rna004_130bps_sup@v5.3.0
  - modified-base model: m6A in DRACH contexts only  (rna004_130bps_sup@v5.3.0_m6A_DRACH@v1)
  - poly(A) estimation
  - minimap2 preset passed through (-x map-ont -N 10 -k 14)
Each BAM is sorted and indexed in the same loop.
Output: one sorted, indexed BAM + Dorado log per sample in dir_bam.
