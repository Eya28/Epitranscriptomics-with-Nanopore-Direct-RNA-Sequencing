#!/bin/bash
#SBATCH --job-name=modbam_summary_all
#SBATCH --output=/path/to/slurm_logs/modbam_summary_all.out
#SBATCH --error=/path/to/slurm_logs/modbam_summary_all.err
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=32g
#SBATCH --time=4:00:00

modkit=$HOME/tool/dist_modkit_v0.6.4_cd85862/modkit
threads=4

dir_in=/path/to/bam_v49
summary_dir=/path/to/modbam_summaries

mkdir -p "$summary_dir"
mkdir -p log

# Initialise lowest values with high numbers
min_A=1.0
min_C=1.0
min_G=1.0
min_T=1.0

for file in "$dir_in"/*.sorted.bam; do
    name=$(basename "$file" _dorado.sorted.bam)
    echo "=== Processing: $name ==="

    # Run summary and save output
    $modkit modbam summary \
        --num-reads 10000 \
        -t $threads \
        "$file" > "$summary_dir/${name}_summary.txt" 2>&1

    # Extract thresholds from this sample
    A=$(grep "pass_threshold_A" "$summary_dir/${name}_summary.txt" | awk '{print $2}')
    C=$(grep "pass_threshold_C" "$summary_dir/${name}_summary.txt" | awk '{print $2}')
    G=$(grep "pass_threshold_G" "$summary_dir/${name}_summary.txt" | awk '{print $2}')
    T=$(grep "pass_threshold_T" "$summary_dir/${name}_summary.txt" | awk '{print $2}')

    echo "$name -> A:$A C:$C G:$G T:$T"

    # Update minimums using python for float comparison
    min_A=$(python3 -c "print(min($min_A, $A))")
    min_C=$(python3 -c "print(min($min_C, $C))")
    min_G=$(python3 -c "print(min($min_G, $G))")
    min_T=$(python3 -c "print(min($min_T, $T))")

done

echo ""
echo "========================================"
echo "LOWEST THRESHOLDS ACROSS ALL SAMPLES:"
echo "========================================"
echo "--filter-threshold A:$min_A"
echo "--filter-threshold C:$min_C"
echo "--filter-threshold G:$min_G"
echo "--filter-threshold T:$min_T"
echo "========================================"
