#!/bin/bash
#SBATCH --job-name=dss_input
#SBATCH --output=/path/to/slurm_logs/dss_input.out
#SBATCH --error=/path/to/slurm_logs/dss_input.err
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=32g
#SBATCH --time=5-00:00:00

dir_pileup=/path/to/modkit_pileup
dir_dss=/path/to/dss_input


for bed in "$dir_pileup"/*_mod.bed.gz; do
    echo "Processing: $bed"
    name=$(basename "$bed" _mod.bed.gz)


    nfiles=$(find "$dir_dss" -maxdepth 1 -type f -name "${name}_dss_*.txt" | wc -l)

    if [[ "$nfiles" -eq 8 ]]; then
        echo "Skipping $name (already processed: $nfiles/8 files)"
        continue
    else
        echo "Processing $name ($nfiles/8 files found)"
    fi



    out_a="$dir_dss/${name}_dss_a.txt"
    out_17596="$dir_dss/${name}_dss_17596.txt"
    out_69426="$dir_dss/${name}_dss_69426.txt"
    out_m="$dir_dss/${name}_dss_m.txt"
    out_19228="$dir_dss/${name}_dss_19228.txt"
    out_19229="$dir_dss/${name}_dss_19229.txt"
    out_17802="$dir_dss/${name}_dss_17802.txt"
    out_19227="$dir_dss/${name}_dss_19227.txt"

    # Extract each modification: coverage >= 5 reads
    zcat "$bed" | awk '$10 >= 5 && $4 == "a"     {print $1, $2, $10, $12}' > "$out_a"
    zcat "$bed" | awk '$10 >= 5 && $4 == "17596"  {print $1, $2, $10, $12}' > "$out_17596"
    zcat "$bed" | awk '$10 >= 5 && $4 == "69426"  {print $1, $2, $10, $12}' > "$out_69426"
    zcat "$bed" | awk '$10 >= 5 && $4 == "m"      {print $1, $2, $10, $12}' > "$out_m"
    zcat "$bed" | awk '$10 >= 5 && $4 == "19228"  {print $1, $2, $10, $12}' > "$out_19228"
    zcat "$bed" | awk '$10 >= 5 && $4 == "19229"  {print $1, $2, $10, $12}' > "$out_19229"
    zcat "$bed" | awk '$10 >= 5 && $4 == "17802"  {print $1, $2, $10, $12}' > "$out_17802"
    zcat "$bed" | awk '$10 >= 5 && $4 == "19227"  {print $1, $2, $10, $12}' > "$out_19227"

done

echo "Done! DSS input files are in $dir_dss"
