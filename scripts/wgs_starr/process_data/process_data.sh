#!/bin/bash
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH --mem=256GB
#SBATCH --partition=akundaje,normal
#SBATCH --cpus-per-task=16

module load biology
module load samtools
module load bedtools
set -euo pipefail

bam_file=""
dedup=false
out_dir=""
fragment_min=""
fragment_max=""
chromo_sizes=""
threads=16

for arg in "$@"; do
    case $arg in
        -bam_file=*)      bam_file="${arg#*=}" ;;
        -dedup=*)         dedup="${arg#*=}" ;;
        -out_dir=*)       out_dir="${arg#*=}" ;;
        -fragment_min=*)  fragment_min="${arg#*=}" ;;
        -fragment_max=*)  fragment_max="${arg#*=}" ;;
        -chromo_sizes=*)  chromo_sizes="${arg#*=}" ;;
    esac
done

if [[ -z "$bam_file" || -z "$out_dir" || -z "$chromo_sizes" ]]; then
    echo "Error: Missing required arguments."
    exit 1
fi

if [[ -z "$fragment_min" || -z "$fragment_max" ]]; then
    echo "Error: fragment_min and fragment_max must be set."
    exit 1
fi

mkdir -p "$out_dir"
base_name=$(basename "$bam_file" .bam)

echo "Processing $base_name..."
echo "Config: Min=$fragment_min, Max=$fragment_max, Dedup=$dedup, Threads=$threads"
filter_flags=780
if [ "$dedup" = true ]; then
    # Add 1024 (0x400) to filter out duplicates if requested
    filter_flags=$((780 + 1024))
    echo "Removing duplicates (flag 0x400)..."
fi

filtered_q30_bam="$out_dir/${base_name}.q30.bam"

echo "Step 1: Filtering quality and/or duplicates..."
samtools view -b -F $filter_flags -q 30 -@ "$threads" "$bam_file" > "$filtered_q30_bam"

size_filtered_bam="$out_dir/${base_name}.size_filtered.bam"
echo "Step 2: Filtering fragment size ($fragment_min - $fragment_max bp)..."

samtools view -h "$filtered_q30_bam" | \
awk -v min="$fragment_min" -v max="$fragment_max" \
'substr($0,1,1)=="@" || ($9 >= min && $9 <= max) || ($9 <= -min && $9 >= -max)' | \
samtools view -b > "$size_filtered_bam"

name_sorted_bam="$out_dir/${base_name}.name_sorted.bam"
bed_file="$out_dir/${base_name}.bed"
bedgraph="$out_dir/${base_name}.bg"
bigwig="$out_dir/${base_name}.bw"

echo "Step 3: Name sorting..."
samtools sort -n -@ "$threads" "$size_filtered_bam" -o "$name_sorted_bam"

echo "Step 4: Generating BEDPE and BedGraph..."
bedtools bamtobed -bedpe -i "$name_sorted_bam" | \
awk -v OFS='\t' '{print $1, $2, $6}' | \
sort -k1,1 -k2,2n > "$bed_file"

bedtools genomecov -bg -i "$bed_file" -g "$chromo_sizes" > "$bedgraph"

echo "Step 5: Converting to BigWig..."
bedGraphToBigWig "$bedgraph" "$chromo_sizes" "$bigwig"

echo "Success! Output generated at: $bigwig"