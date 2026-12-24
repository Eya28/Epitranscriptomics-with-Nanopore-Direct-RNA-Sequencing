#!/bin/bash
#SBATCH --job-name=qc_bams_DRACH
#SBATCH --output=/path/to/slurm_logs/qc_bams_DRACH.out
#SBATCH --error=/path/to/slurm_logs/qc_bams_DRACH.err
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=5
#SBATCH --mem=96g
#SBATCH --time=3-00:00:00

set -eo pipefail

source /path/to/miniconda3/etc/profile.d/conda.sh
export JAVA_HOME=""
conda activate m6anet_env

threads=5

base_root="/path/to/output"

bam_list="${base_root}/bam_list.txt"


while read -r sample out_bam; do

    [[ -z "$sample" ]] && continue

    
    echo "Sample: $sample"
    echo "Input BAM: $out_bam"


    base_dir="${base_root}/${sample}"


    bam_dir=$(dirname "$out_bam")
    sorted_bam="${bam_dir}/${sample}_dorado.sorted.bam"

    if [[ ! -f "$sorted_bam" ]]; then
    echo "Sorting BAM..."
    samtools sort -@ "$threads" -o "$sorted_bam" "$out_bam"
else
    echo "Sorted BAM already exists, skipping sort."
fi

if [[ ! -f "${sorted_bam}.bai" ]]; then
    echo "Indexing sorted BAM..."
    samtools index "$sorted_bam"
else
    echo "BAM index already exists, skipping index."
fi



done < "$bam_list"

echo "ALL DONE"
