# RNA004 modkit thresholds (SLURM, CPU)

Runs `modkit modbam summary` on every sorted BAM, extracts the pass thresholds per base (A, C, G, T) and reports the LOWEST value across all samples for each base. These minima are the --filter-threshold values to use in RNA004_modkit_pileup.sh.

Requirements: modkit binary (path below), python3, samtools-indexed BAMs
