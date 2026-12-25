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


# BedMethyl -> DSS input files (SLURM, CPU)

For each <sample>_mod.bed.gz pileup: extracts one tab-separated file per modification type (positions with coverage >= 5 reads), in the format expected by the DSS differential-modification analysis.
Modifications extracted:
-   a     = m6A                  -> *_dss_a.txt
-   17596 = m6A alternative code -> *_dss_17596.txt
-   69426 = ac4C / alt. A mod    -> *_dss_69426.txt
-   m     = 5mC                  -> *_dss_m.txt
-   19228 = C modification       -> *_dss_19228.txt
-   19229 = G modification       -> *_dss_19229.txt
-   17802 = pseudouridine         -> *_dss_17802.txt
-   19227 = T modification       -> *_dss_19227.txt


Requirements:
input: bedMethyl files from RNA004_modkit_pileup.sh
