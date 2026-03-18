#!/bin/bash

ref_fasta=""
chrom_sizes=""
blacklist_region=""
all_peak=""
genomewide_gc=""
output_dir=""
fold=""
inputlen=0
additional_mask_region=""
# Parse command line options
while [[ $# -gt 0 ]]; do
    case "$1" in
        -ref_fasta=*)
            ref_fasta="${1#*=}"
            ;;
        -chrom_sizes=*)
            chrom_sizes="${1#*=}"
            ;;
        -blacklist_region=*)
            blacklist_region="${1#*=}"
            ;;
        -all_peak=*)
            all_peak="${1#*=}"
            ;;
        -genomewide_gc=*)
            genomewide_gc="${1#*=}"
            ;;
        -output_dir=*)
            output_dir="${1#*=}"
            ;;
        -fold=*)
            fold="${1#*=}"
            ;;
        -inputlen=*)
            inputlen="${1#*=}"
            ;;
        -additional_mask_region=*)
            additional_mask_region="${1#*=}"
            ;;
        *)
            IFS="=" read -ra parts <<< "$1"
            echo "Invalid option: "${parts[0]}""
            exit 1
            ;;
    esac
    shift
done
echo "ref_fasta: $ref_fasta"
echo "chrom_sizes: $chrom_sizes"
echo "blacklist_region: $blacklist_region"
echo "all_peak: $all_peak"
echo "genomewide_gc: $genomewide_gc"
echo "output_dir: $output_dir"
echo "inputlen: $inputlen"
echo "additional_mask_region: $additional_mask_region"
logfile=$output_dir/negatives.log
flank_size=$(( inputlen/2 ))

mkdir -p $output_dir
function timestamp {
    # Function to get the current time with the new line character
    # removed 
    
    # current time
    date +"%Y-%m-%d_%H-%M-%S" | tr -d '\n'
}

## step1 : merge peaks and blacklist region as exclude.bed
echo $( timestamp ): "bedtools slop -i $blacklist_region -g $chrom_sizes -b $flank_size > $output_dir/blacklist_slop${flank_size}.bed" | tee -a $logfile
bedtools slop -i $blacklist_region -g $chrom_sizes -b $flank_size | cut -d$'\t' -f 1-3 > $output_dir/blacklist_slop${flank_size}.bed 

echo $( timestamp ): "bedtools slop -i $all_peak -g $chrom_sizes -b $flank_size | cut -d$'\t' -f 1-3 > $output_dir/peaks_slop${flank_size}.bed" | tee -a $logfile
bedtools slop -i $all_peak -g $chrom_sizes -b $flank_size | cut -d$'\t' -f 1-3  > $output_dir/peaks_slop${flank_size}.bed 

if ! [[ -z $additional_mask_region ]];
then    
        echo $( timestamp ): "bedtools slop -i $additional_mask_region -g $chrom_sizes -b $flank_size | cut -d$'\t' -f 1-3  > $output_dir/additional_mask_region_slop${flank_size}.bed" | tee -a $logfile
        bedtools slop -i $additional_mask_region -g $chrom_sizes -b $flank_size | cut -d$'\t' -f 1-3  > $output_dir/additional_mask_region_slop${flank_size}.bed 

        echo $( timestamp ): "cat $output_dir/blacklist_${flank_size}.bed $output_dir/peaks_slop${flank_size}.bed $output_dir/additional_mask_region_slop${flank_size}.bed | bedtools sort | bedtools merge -i stdin > $output_dir/exclude.bed" | tee -a $logfile
        cat $output_dir/blacklist_slop${flank_size}.bed $output_dir/peaks_slop${flank_size}.bed $output_dir/additional_mask_region_slop${flank_size}.bed | bedtools sort | bedtools merge -i stdin > $output_dir/exclude.bed

else
        echo $( timestamp ): "cat $output_dir/blacklist_${flank_size}.bed $output_dir/peaks_slop${flank_size}.bed | bedtools sort | bedtools merge -i stdin > $output_dir/exclude.bed" | tee -a $logfile
        cat $output_dir/blacklist_slop${flank_size}.bed $output_dir/peaks_slop${flank_size}.bed | bedtools sort | bedtools merge -i stdin > $output_dir/exclude.bed
fi

echo $( times tamp ): "rm $output_dir/blacklist_slop${flank_size}.bed" | tee -a $logfile
rm $output_dir/blacklist_slop${flank_size}.bed

echo $( timestamp ): "rm $output_dir/peaks_slop${flank_size}.bed" | tee -a $logfile
rm $output_dir/peaks_slop${flank_size}.bed

if ! [[ -z $additional_mask_region ]];
then  
        echo $( timestamp ): "rm $output_dir/additional_mask_region_slop${flank_size}.bed" | tee -a $logfile
        rm $output_dir/additional_mask_region_slop${flank_size}.bed
fi
exclude_bed=$output_dir/exclude.bed

# step2 : calculate GC content for positive sequence
echo $( timestamp ): "get gc content of the positive sequences" | tee -a $logfile
echo $( timestamp ): "python get_gc_content.py \\
        --input_bed $all_peak \\
        --genome $ref_fasta \\
        --chrom_sizes $chrom_sizes \\
	--inputlen $inputlen
        --output_prefix $output_dir/foreground.gc " | tee -a $logfile

python get_gc_content.py \
        --input_bed $all_peak \
        --genome $ref_fasta \
        --chrom_sizes $chrom_sizes \
	    --inputlen $inputlen \
        --output_prefix $output_dir/foreground.gc  | tee -a $logfile

# step3: gnerate candidate negatives
echo $( timestamp ): "get candidate negative bed" | tee -a $logfile
echo $( timestamp ): "bedtools intersect -v -a $genomewide_gc -b $exclude_bed  > $output_dir/candidate.negatives.bed" | tee -a $logfile
bedtools intersect -v -a $genomewide_gc -b $exclude_bed  > $output_dir/candidate.negatives.bed

# step4: find negatives 
echo $( timestamp ): "find regions in candidate negative bed that gc-match wth foreground" | tee -a $logfile
echo $( timestamp ): "python ./get_gc_matched_negatives.py \\
        --candidate_negatives $output_dir/candidate.negatives.bed \\
        --foreground_gc_bed $output_dir/foreground.gc.bed \\
        --output_prefix $output_dir/negatives \\
        --chr_fold_path $fold \\
        --neg_to_pos_ratio_train 1" | tee -a $logfile
python ./get_gc_matched_negatives.py \
        --candidate_negatives $output_dir/candidate.negatives.bed \
        --foreground_gc_bed $output_dir/foreground.gc.bed \
        --output_prefix $output_dir/negatives \
        --chr_fold_path $fold \
        --neg_to_pos_ratio_train 1 | tee -a $logfile

echo $( timestamp ): "awk -v OFS=\"\t\" flank_size=$flank_size '{print \$1, \$2, \$3, \".\",  \".\", \".\", \".\", \".\", \".\", \"flank_size\"}\' $output_dir/negatives.bed > $output_dir/negatives_with_summit.bed" | tee -a $logfile
awk -v OFS="\t" -v flank_size=$flank_size '{print $1, $2, $3, ".",  ".", ".", ".", ".", ".", flank_size}' $output_dir/negatives.bed > $output_dir/negatives_with_summit.bed
