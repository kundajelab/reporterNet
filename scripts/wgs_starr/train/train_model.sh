#!/bin/bash
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=128GB
#SBATCH --partition=akundaje,gpu,owners

module load cuda/11.2.0 
module load cudnn/8.1.1.33


DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")
OUTPUT_DIR=$(python -c "from reporterNet.utils.paths import OUTPUT_DIR; print(OUTPUT_DIR)")
RNA_DIR=$DATA_DIR/wgs_starr/rna/
DNA_DIR=$DATA_DIR/wgs_starr/dna/


fold=$1
negative_ratio=0.5
output_dir=$OUTPUT_DIR/models/wgs_starr/five_fold_models/

mkdir -p $output_dir

fold_json=$REF_DIR/splits/fold_${fold}.json
rna_peak=$RNA_DIR/merged_rna_peaks/peaks_filtered.narrowPeak
rna_nonpeak=$RNA_DIR/negatives_filtered/fold${fold}/negatives_with_summit.bed
dna_bigwig=$DNA_DIR/ENCFF778LRW.bw
rna_bigwig=$RNA_DIR/rna_merged.bw

reporterNet-train \
   --assay_type 'starr' \
   --output_prefix $output_dir/model_fold${fold} \
   --fold $fold_json \
   --input_seq_len  500 \
   --rna_peak $rna_peak \
   --rna_nonpeak $rna_nonpeak \
   --dna_bigwig  $dna_bigwig \
   --rna_bigwig $rna_bigwig \
   --bw_output_size 100 \
   --dilation_rates "2,4,8,16,32,32,32,32" \
   --dropout_rate 0.1 \
   --learning_rate 5e-4 \
   --max_jitter 50 \
   --rna_nonpeak_ratio ${negative_ratio} \
   --batch_size 256 \
   --genome $REF_DIR/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta \
   --dna_factor 0.5 

reporterNet-eval \
    --assay_type 'starr' \
    --model_path $output_dir/model_fold${fold}.h5 \
    --fold $fold_json \
    --input_seq_len 500 \
    --rna_peak  $rna_peak \
    --rna_nonpeak $rna_nonpeak \
    --dna_bigwig  $dna_bigwig \
    --rna_bigwig $rna_bigwig \
    --bw_output_size 100 \
    --genome $REF_DIR/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta \
    --output_prefix $output_dir/model_fold${fold}_predictions \
    --reverse_complement True \
    --dna_factor 0.5