#!/bin/bash
DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")
RNA_DIR=$DATA_DIR/atac_starr/rna/fragment_100_500
DNA_DIR=$DATA_DIR/atac_starr/dna/fragment_100_500
peak_file=$RNA_DIR/merged_rna_peaks_pval-3/peaks_filtered.narrowPeak

fold=$1
inputlen=500
./generate_negative_examples.sh -ref_fasta=$REF_DIR/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta \
                             -chrom_sizes=$REF_DIR/hg38/GRCh38_EBV.chrom.sizes.tsv \
                             -blacklist_region=$REF_DIR/hg38/ENCFF356LFX.bed \
                             -all_peak=$peak_file \
                             -genomewide_gc=$RNA_DIR/negatives/genomewide_gc_hg38_stride_100_inputlen_${inputlen}_output100_dna_count_1000.bed \
                             -fold=$REF_DIR/splits/fold_${fold}.json \
                             -inputlen=$inputlen \
                             -output_dir=$RNA_DIR/negatives_filtered_pval-3/fold${fold} \
