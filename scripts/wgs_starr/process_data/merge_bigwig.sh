#!/bin/bash
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH --mem=256GB
#SBATCH --partition=akundaje,normal

chromo_sizes=""
bigwig_dir=""
bigwig_list=""
bigwig_merged=""

# Parse command line options
while [[ $# -gt 0 ]]; do
    case "$1" in
        -chromo_sizes=*)
            chromo_sizes="${1#*=}"
            ;;
        -bigwig_dir=*)
            bigwig_dir="${1#*=}"
            ;;
        -bigwig_merged=*)
            bigwig_merged="${1#*=}"
            ;;
        -bigwig_list=*)
            IFS=',' read -ra bigwig_list <<< "${1#*=}"
            ;;
        *)
            echo "Invalid option: $1"
            exit 1
            ;;
    esac
    shift
done

echo "chromo_sizes: $chromo_sizes"
echo "bigwig_list: ${bigwig_list[@]}"
echo "bigwig_dir: $bigwig_dir"
echo "bigwig_merged: $bigwig_merged"

bigwig_merged=$bigwig_dir/$bigwig_merged
bedgraph=$bigwig_dir/$(basename $bigwig_merged .bw).bedgraph
echo $bedgraph

# Loop through the file using a while loop
full_paths=()
for bigwig_file in "${bigwig_list[@]}"; do
    # Append directory path to each file and store in the array
    full_paths+=("$bigwig_dir/$bigwig_file")
done
echo "wiggletools write_bg $bedgraph sum ${full_paths[@]}"
echo "bedGraphToBigWig $bedgraph $chromo_sizes $bigwig_merged"
wiggletools write_bg $bedgraph sum ${full_paths[@]}
bedGraphToBigWig $bedgraph $chromo_sizes $bigwig_merged
