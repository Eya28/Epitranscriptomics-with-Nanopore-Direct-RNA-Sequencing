# RNA004 basecalling with Dorado: DRACH-restricted m6A model (SLURM, GPU)

Basecalls each POD5 directory listed in a list file (one path per line), sample name extracted from the path, with:
  - model rna004_130bps_sup@v5.3.0
  - modified-base model: m6A in DRACH contexts only  (rna004_130bps_sup@v5.3.0_m6A_DRACH@v1)
  - poly(A) estimation
  - minimap2 preset passed through (-x map-ont -N 10 -k 14)
Each BAM is sorted and indexed in the same loop.
Output: one sorted, indexed BAM + Dorado log per sample in dir_bam.


# RNA004 BAM sort and index (SLURM, CPU)

For each sample from a two-column bam_list.txt (sample_ID<TAB>bam_path):
  1. Sort the Dorado BAM (samtools sort) - skipped if already sorted
  2. Index it (samtools index) - skipped if index exists
Standalone sorting utility: the DRACH basecalling script already sorts and indexes in-loop; use this one to (re)sort BAMs afterwards.
