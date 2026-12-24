#!/bin/bash
#SBATCH --job-name=qc_bams
#SBATCH --output=/path/to/slurm_logs/qc_bams.out
#SBATCH --error=/path/to/slurm_logs/qc_bams.err
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=5
#SBATCH --mem=80g
#SBATCH --time=1-00:00:00

set -eo pipefail

source /path/to/miniconda3/etc/profile.d/conda.sh
export JAVA_HOME=""
conda activate m6anet_env

threads=5

base_root="/path/to/output"

bam_list="${base_root}/bam_list.txt"


while read -r sample out_bam; do

  [[ -z "$sample" ]] && continue

  echo "======================================"
  echo "Sample: $sample"
  echo "Input BAM: $out_bam"
  echo "======================================"

  base_dir="${base_root}/${sample}"
  dir_qc="${base_dir}/qc"
  dir_nanocount="${base_dir}/nanocount"

  mkdir -p "$dir_qc" "$dir_nanocount"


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

  echo "Running samtools quickcheck..."
  samtools quickcheck -v "$sorted_bam" > "${dir_qc}/quickcheck.txt" 2>&1

  echo "Counting reads..."
  samtools view -c "$sorted_bam" > "${dir_qc}/read_count.txt"

  echo "Generating flagstat..."
  samtools flagstat "$sorted_bam" > "${dir_qc}/flagstat.txt"

  echo "Generating samtools stats..."
  samtools stats "$sorted_bam" > "${dir_qc}/samtools_stats.txt"

  echo "Running NanoCount..."
  NanoCount \
    -i "$sorted_bam" \
    -b "${dir_nanocount}/aligned_reads_selected.bam" \
    --extra_tx_info \
    -o "${dir_nanocount}/tx_counts.tsv"


  echo "DONE: $sample"

done < "$bam_list"

conda activate qc_plot
echo "Running MultiQC..."

multiqc "${base_root}" \
  -o "${base_root}/multiqc_report" \
  --force

echo "ALL DONE"
