#!/bin/bash
#SBATCH --job-name=modkit
#SBATCH --output=/path/to/slurm_logs/modkit_pileup.out
#SBATCH --error=/path/to/slurm_logs/modkit_pileup.err
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=20
#SBATCH --mem=64g
#SBATCH --time=7-12:00

source /path/to/miniconda3/etc/profile.d/conda.sh
export JAVA_HOME=""
conda activate m6anet_env

set -eo pipefail

modkit=$HOME/tool/dist_modkit_v0.6.4_cd85862/modkit

threads=20

dir_in=/path/to/bam_v49

dir_pileup=/path/to/modkit_pileup

for file in $dir_in/*.sorted.bam; do
        echo "Processing: $file"
        name=$(basename "$file" .sorted.bam)
        echo "Sample name: $name"

        # pileup generate bed file
        bed_methyl="$dir_pileup/${name}_mod.bed.gz"
        log_pileup="$dir_pileup/${name}_pileup.log"


        modkit pileup \
        --log-filepath "$log_pileup" \
        -t $threads \
        --bgzf \
        --bgzf-threads 20 \
        --header \
        --filter-threshold A:0.75 \
        --filter-threshold C:0.85 \
        --filter-threshold G:0.80 \
        --filter-threshold T:0.90 \
        --mod-threshold a:0.75 \
        --mod-threshold 17596:0.75 \
        --mod-threshold 69426:0.75 \
        --mod-threshold m:0.85 \
        --mod-threshold 19228:0.85 \
        --mod-threshold 19229:0.80 \
        --mod-threshold 17802:0.90 \
        --mod-threshold 19227:0.90 \
        --prefix "$name" \
        --high-depth \
        "$file" \
        "$bed_methyl"

done
