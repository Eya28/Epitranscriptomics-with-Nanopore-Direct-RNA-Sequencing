#!/bin/bash
#=======================================================================
# RNA002 m6A modification detection with f5c + m6Anet (SLURM)
#
# Per sample (read from a four-column list file:
# sample_ID<TAB>fast5_dir<TAB>fastq<TAB>sorted_bam):
#   1. f5c index        : index FASTQ against FAST5 signal
#   2. f5c eventalign   : align nanopolish events to the transcriptome (--rna)
#   3. m6anet dataprep  : prepare eventalign output for the model
#   4. m6anet inference : per-site m6A probability (data.result.csv,
#                         the input of the downstream R analysis)
#
# Requirements:
#   conda env: m6anet_env (f5c, m6Anet)
#=======================================================================
#SBATCH --job-name=f5c_m6anet_RNA002
#SBATCH --output=/path/to/slurm_logs/%x_%j.out
#SBATCH --error=/path/to/slurm_logs/%x_%j.err
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=20
#SBATCH --mem=100g
#SBATCH --time=8-00:00:00

set -eo pipefail

source /path/to/conda.sh
export JAVA_HOME=""

conda activate m6anet_env

threads="${SLURM_CPUS_PER_TASK}"

base_root="/path/to/output"
full_path="/path/to/full_path.txt"
ref="/path/to/gencode.v49.transcripts.fa"

which f5c
which m6anet



while read -r sample fast5_path fastq bam_sorted
do
  [[ -z "$sample" || "$sample" == \#* ]] && continue

  echo "Sample: $sample"
  echo "FAST5: $fast5_path"
  echo "FASTQ: $fastq"
  echo "BAM: $bam_sorted"

  if [[ ! -d "$fast5_path" ]]; then
    echo "ERROR: FAST5 path not found for $sample"
    echo "$fast5_path"
    exit 1
  fi

  if [[ ! -f "$fastq" ]]; then
    echo "ERROR: FASTQ not found for $sample"
    echo "$fastq"
    exit 1
  fi

  if [[ ! -f "$bam_sorted" ]]; then
    echo "ERROR: BAM not found for $sample"
    echo "$bam_sorted"
    exit 1
  fi

  if [[ ! -f "${bam_sorted}.bai" ]]; then
    echo "ERROR: BAM index not found for $sample"
    echo "${bam_sorted}.bai"
    exit 1
  fi

  sample_dir="${base_root}/${sample}"
  m6a_dir="${sample_dir}/m6anet"
  mkdir -p "$m6a_dir"

  echo "Step 1: f5c index"

  if [[ -s "${fastq}.index" ]]; then
    echo "f5c index already exists, skipping index."
  else
    f5c index \
      -d "$fast5_path" \
      "$fastq"
  fi

  echo "Step 2: f5c eventalign"

  eventalign="${m6a_dir}/eventalign.txt"

  if [[ -s "$eventalign" ]]; then
    echo "eventalign already exists, skipping eventalign."
  else
    f5c eventalign \
      -r "$fastq" \
      -b "$bam_sorted" \
      -g "$ref" \
      --rna \
      --scale-events \
      --secondary=no \
      --skip-unreadable=yes \
      -t "$threads" \
      --signal-index \
      -o "$eventalign"
  fi

  echo "Step 3: m6Anet dataprep"

  dataprep_dir="${m6a_dir}/dataprep"
  mkdir -p "$dataprep_dir"

  if [[ -s "${dataprep_dir}/data.info" ]]; then
    echo "m6Anet dataprep already exists, skipping dataprep."
  else
    m6anet dataprep \
      --eventalign "$eventalign" \
      --out_dir "$dataprep_dir" \
      --n_processes "$threads"
  fi

  echo "Step 4: m6Anet inference"

  infer_dir="${m6a_dir}/inference"
  mkdir -p "$infer_dir"

  if [[ -s "${infer_dir}/data.result.csv" ]]; then
    echo "m6Anet inference already exists, skipping inference."
  else
    m6anet inference \
      --input_dir "$dataprep_dir" \
      --out_dir "$infer_dir" \
      --n_processes "$threads"
  fi

  echo "m6A outputs for $sample:"
  echo "$infer_dir"

  echo "DONE: $sample"

done < "$full_path"
