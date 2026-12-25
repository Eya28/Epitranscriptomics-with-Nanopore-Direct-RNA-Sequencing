# Modkit thresholds (SLURM, CPU)

Runs `modkit modbam summary` on every sorted BAM, extracts the pass thresholds per base (A, C, G, T) and reports the LOWEST value across all samples for each base. These minima are the --filter-threshold values to use in RNA004_modkit_pileup.sh.

Requirements: modkit binary (path below), python3, samtools-indexed BAMs


# Modkit pileup: per-sample bedMethyl files (SLURM, CPU)

Runs `modkit pileup` on every sorted BAM to produce one bgzipped bedMethyl file per sample, with base-level filter thresholds and per-modification thresholds:
-   a     = m6A                 (threshold 0.75)
-   17596 = m6A alternative code(0.75)
-   69426 = ac4C / alternative A mod (0.75)
-   m     = 5mC                 (0.85)
-   19228 = C modification      (0.85)
-   19229 = G modification      (0.80)
-   17802 = pseudouridine       (0.90)
-   19227 = T modification      (0.90)
The --filter-threshold values are the minima computed by RNA004_modkit_thresholds.sh - keep the two consistent.

Requirements: modkit binary (path below); BAMs sorted and indexed
