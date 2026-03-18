#!/bin/bash
DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")
RNA_DIR=$DATA_DIR/atac_starr/rna/fragment_100_500
DNA_DIR=$DATA_DIR/atac_starr/dna/fragment_100_500

input_size=500
peak_file=$RNA_DIR/merged_rna_peaks_pval-3/merged_rna_peaks_peaks.narrowPeak
blacklist_region=$REF_DIR/hg38/ENCFF356LFX.bed
output_dir=$RNA_DIR/merged_rna_peaks_pval-3/
chrom_sizes=$REF_DIR/hg38/GRCh38_EBV.chrom.sizes.tsv
flank_size=$(( input_size/2 ))

echo "Slop blacklist: bedtools slop -i $blacklist_region -g $chrom_sizes -b $flank_size > $output_dir/blacklist_slop${flank_size}.bed" | tee -a $logfile

bedtools slop -i $blacklist_region -g $chrom_sizes -b $flank_size | cut -d$'\t' -f 1-3 > $output_dir/blacklist_slop${flank_size}.bed 

filtered_peaks="$output_dir/peaks_filtered.narrowPeak"
echo "Filter overlaps: bedtools intersect -v -a $peak_file -b $output_dir/blacklist_slop${flank_size}.bed > $filtered_peaks" | tee -a $logfile

bedtools intersect -v \
    -a $peak_file \
    -b $output_dir/blacklist_slop${flank_size}.bed \
    > $filtered_peaks


# input_size=500
# peak_file=$DNA_DIR/merged_dna_peaks/merged_dna_peaks_peaks.narrowPeak
# blacklist_region=$REF_DIR/hg38/ENCFF356LFX.bed
# output_dir=$DNA_DIR/merged_dna_peaks/
# chrom_sizes=$REF_DIR/hg38/GRCh38_EBV.chrom.sizes.tsv
# flank_size=$(( input_size/2 ))

# echo "Slop blacklist: bedtools slop -i $blacklist_region -g $chrom_sizes -b $flank_size > $output_dir/blacklist_slop${flank_size}.bed" | tee -a $logfile

# bedtools slop -i $blacklist_region -g $chrom_sizes -b $flank_size | cut -d$'\t' -f 1-3 > $output_dir/blacklist_slop${flank_size}.bed 

# filtered_peaks="$output_dir/peaks_filtered.narrowPeak"
# echo "Filter overlaps: bedtools intersect -v -a $peak_file -b $output_dir/blacklist_slop${flank_size}.bed > $filtered_peaks" | tee -a $logfile

# bedtools intersect -v \
#     -a $peak_file \
#     -b $output_dir/blacklist_slop${flank_size}.bed \
#     > $filtered_peaks