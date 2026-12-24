#!/bin/bash
#=======================================================================
# RNA002 alignment & transcript quantification pipeline (SLURM)
#
# Per sample (read from a two-column bam_list.txt: sample_ID<TAB>bam_path):
#   1. BAM -> FASTQ (samtools fastq)
#   2. Alignment to the GENCODE v49 transcriptome reference (minimap2 map-ont)
#   3. BAM sorting (samtools sort) and indexing (samtools index)
#   4. QC: quickcheck, read counts, flagstat, samtools stats
#   5. Transcript quantification (NanoCount)
# Finishes with a MultiQC report over the whole run.
#
# Usage (SLURM cluster):
#   sbatch RNA002_alignment_nanocount.sh
#
# Requirements:
#   conda envs: m6anet_env (minimap2, samtools, NanoCount), qc_plot (MultiQC)
#   Edit the paths below: base_root, bam_list, ref, slurm_logs
#=======================================================================
#SBATCH --job-name=RNA002_v49_alignment
#SBATCH --output=/path/to/slurm_logs/%x_%j.out
#SBATCH --error=/path/to/slurm_logs/%x_%j.err
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=64g
#SBATCH --time=2-00:00:00

set -eo pipefail

source /path/to/conda.sh
export JAVA_HOME=""


conda activate m6anet_env

module load samtools

threads=8


base_root="/path/to/output"
bam_list="/path/to/bam_list.txt"
ref="/path/to/gencode.v49.transcripts.fa"

echo "Checking reference..."
if [[ ! -f "$ref" ]]; then
    echo "ERROR: Reference not found: $ref"
    exit 1
fi

echo "Starting processing..."

while read -r sample input_bam
do
    [[ -z "$sample" || "$sample" == \#* ]] && continue


sample_dir="${base_root}/${sample}"

    dir_fastq="${sample_dir}/fastq"
    dir_align="${sample_dir}/alignment"
    dir_qc="${sample_dir}/qc"
    dir_nanocount="${sample_dir}/nanocount"

    mkdir -p \
        "$dir_fastq" \
        "$dir_align" \
        "$dir_qc" \
        "$dir_nanocount"

   
    echo "Sample: $sample"
    echo "Input BAM: $input_bam"
    

    if [[ ! -f "$input_bam" ]]; then
        echo "ERROR: input BAM not found for $sample"
        echo "$input_bam"
        exit 1
    fi


    fastq="${dir_fastq}/${sample}.merged.fastq.gz"
    sorted_bam="${dir_align}/${sample}.v49.sorted.bam"

    echo "Step 1: BAM to FASTQ"

    if [[ -s "$fastq" ]]; then
        echo "FASTQ already exists, skipping: $fastq"
    else
        samtools fastq -@ "$threads" "$input_bam" | gzip > "$fastq"
        echo "FASTQ generated:"
        ls -lh "$fastq"
    fi

    echo "Step 2: Alignment on v49 transcript reference"

    if [[ -s "$sorted_bam" ]]; then
        echo "Sorted BAM already exists, skipping alignment: $sorted_bam"
    else
        minimap2 -ax map-ont -t "$threads" "$ref" "$fastq" | \
            samtools sort -@ "$threads" -o "$sorted_bam"
 	echo "Aligned and sorted BAM generated:"
        ls -lh "$sorted_bam"
    fi

    echo "Step 3: Indexing BAM"

    if [[ -s "${sorted_bam}.bai" ]]; then
        echo "BAM index already exists, skipping index."
    else
        samtools index -@ "$threads" "$sorted_bam"
    fi

    echo "Step 4: QC"

    samtools quickcheck -v "$sorted_bam" > "${dir_qc}/quickcheck.txt" 2>&1 || {
        echo "ERROR: quickcheck failed for $sample"
        exit 1
    }

    samtools view -c "$sorted_bam" > "${dir_qc}/read_count.txt"
    samtools flagstat "$sorted_bam" > "${dir_qc}/flagstat.txt"
    samtools stats "$sorted_bam" > "${dir_qc}/samtools_stats.txt"

    echo "Step 5: NanoCount"

    if [[ -s "${dir_nanocount}/tx_counts.tsv" ]]; then
        echo "NanoCount output already exists, skipping."
    else
        NanoCount \
            -i "$sorted_bam" \
            -b "${dir_nanocount}/aligned_reads_selected.bam" \
            --extra_tx_info \
            -o "${dir_nanocount}/tx_counts.tsv"
    fi

    echo "DONE: $sample"

done < "$bam_list"

echo "Running MultiQC..."

conda activate qc_plot

multiqc "$base_root" \
    -o "${base_root}/multiqc_report" \
    --force

echo "ALL DONE"


