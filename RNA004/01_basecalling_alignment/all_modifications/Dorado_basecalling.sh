#!/bin/bash
#=======================================================================
# RNA004 basecalling with Dorado - all modification models (SLURM, GPU)
#
# Basecalls each POD5 directory listed in a list file (one path per line),
# extracting the sample name from the path, with:
#   - model rna004_130bps_sup@v5.3.0
#   - modified-base models: 2OmeG, inosine+m6A+2OmeA, m5C+2OmeC, pseU+2OmeU
#   - poly(A) estimation
#   - minimap2 preset passed through (-x map-ont -N 10 -k 14) for
#     transcriptome alignment in the same pass
# Output: one BAM + Dorado log per sample in dir_bam.
#
# Usage (SLURM cluster, GPU partition):
#   sbatch RNA004_dorado_basecalling.sh
#
# Requirements:
#   conda env: m6anet_env (Dorado binary called by absolute path)
#   Edit the paths below: conda.sh, dorado dir, reference, dir_bam,
#   list_pod5, slurm_logs
#=======================================================================
#SBATCH --job-name=dorado2
#SBATCH --output=/path/to/slurm_logs/dorado2_%j.out
#SBATCH --error=/path/to/slurm_logs/dorado2_%j.err
#SBATCH --partition=gpu
#SBATCH --gpus=1
#SBATCH --cpus-per-task=15
#SBATCH --mem=80g
#SBATCH --time=8-00:00

source /path/to/miniconda3/etc/profile.d/conda.sh
export JAVA_HOME=""
conda activate m6anet_env

set -eo pipefail

threads=15

/path/to/dorado-1.4.0-linux-x64/bin/dorado --version

reference=/path/to/gencode.v49.transcripts.fa

n_sec=10

dir_model=/path/to/dorado-1.4.0-linux-x64/models

dir_bam=/path/to/bam_v49

list_pod5=/path/to/list_pod5.txt

# basecalling

echo "BEFORE LOOP"

while read -r LINE; do
  dir_pod5=$(echo "$LINE" | xargs)
  sample=$(echo $LINE | cut -d "/" -f 7)
  echo "DEBUG PATH: [$dir_pod5]"
  echo $sample
  out_file=$dir_bam/${sample}_dorado.bam
  log_dorado=$dir_bam/${sample}_dorado.log

  /path/to/dorado-1.4.0-linux-x64/bin/dorado basecaller $dir_model/rna004_130bps_sup@v5.3.0 \
    --estimate-poly-a \
    --modified-bases-models $dir_model/rna004_130bps_sup@v5.3.0_2OmeG@v1,$dir_model/rna004_130bps_sup@v5.3.0_inosine_m6A_2OmeA@v1,$dir_model/rna004_130bps_sup@v5.3.0_m5C_2OmeC@v1,$dir_model/rna004_130bps_sup@v5.3.0_pseU_2OmeU@v1 \
    --mm2-opts "-x map-ont -N 10 -k 14" \
    --reference $reference $dir_pod5 > $out_file 2> $log_dorado
done < $list_pod5
