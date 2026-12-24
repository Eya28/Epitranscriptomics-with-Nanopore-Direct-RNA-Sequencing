#!/bin/bash 
#SBATCH --job-name=dorado3_bamSorting
#SBATCH --output=/path/to/slurm_logs/dorado3_bamSorting.out
#SBATCH --error=/path/to/slurm_logs/dorado3_bamSorting.err
#SBATCH --partition=gpu
#SBATCH --gpus=1
#SBATCH --cpus-per-task=18
#SBATCH --mem=98g
#SBATCH --time=9-00:00

source /path/to/miniconda3/etc/profile.d/conda.sh
export JAVA_HOME=""
conda activate m6anet_env

set -eo pipefail

threads=15

/path/to/dorado-1.4.0-linux-x64/bin/dorado --version

reference=/path/to/gencode.v49.transcripts.fa

n_sec=10

dir_model=/path/to/dorado-1.4.0-linux-x64/models

dir_bam=/path/to/bam_v49_DRACH

list_pod5=/path/to/list_pod5.txt

# basecalling

while read -r LINE; do
        dir_pod5=$(echo "$LINE" | xargs)
        sample=$(echo $LINE | cut -d "/" -f 7)
        echo "DEBUG PATH: [$dir_pod5]"
        echo $sample
        out_file=$dir_bam/${sample}_dorado.bam
        log_dorado=$dir_bam/${sample}_dorado.log

        /path/to/dorado-1.4.0-linux-x64/bin/dorado basecaller $dir_model/rna004_130bps_sup@v5.3.0 \
                                        --estimate-poly-a \
                                        --modified-bases-models $dir_model/rna004_130bps_sup@v5.3.0_m6A_DRACH@v1 \
                                        --mm2-opts "-x map-ont -N 10 -k 14" \
                                        --reference $reference $dir_pod5 > $out_file 2> $log_dorado

        # sorting and indexing

       
        echo "Sample: $sample"
        echo "Input BAM: $out_file"
     

        sorted_bam=$dir_bam/${sample}_dorado.sorted.bam

        if [[ ! -f "$sorted_bam" ]]; then
                echo "Sorting BAM..."
                samtools sort -@ "$threads" -o "$sorted_bam" "$out_file"
        else
                echo "Sorted BAM already exists, skipping sort."
        fi

        if [[ ! -f "${sorted_bam}.bai" ]]; then
                echo "Indexing sorted BAM..."
                samtools index "$sorted_bam"
        else
                echo "BAM index already exists, skipping index."
        fi

done < $list_pod5

echo "ALL DONE"
