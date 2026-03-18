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
RNA_DIR=$DATA_DIR/atac_starr/rna/fragment_100_500
DNA_DIR=$DATA_DIR/atac_starr/dna/fragment_100_500

fold=$1
pval=-4
negative_ratio=0.5
dnapeak_ratio=0.5

fold_json=$REF_DIR/splits/fold_${fold}.json
rna_peak=$RNA_DIR/merged_rna_peaks_pval${pval}//peaks_filtered.narrowPeak
rna_nonpeak=$RNA_DIR/negatives_filtered_pval${pval}//fold${fold}/negatives_with_summit.bed
dna_peak=$DNA_DIR/merged_dna_peaks/top_100000_pval_peaks.narrowPeak
output_dir=$OUTPUT_DIR/models/atac_starr/five_fold_models_with_dnapeaks/
# dna_bigwig=$DNA_DIR/dna_merged.bw
# rna_bigwig=$RNA_DIR/rna_merged.bw

dna_bigwig=/scratch/users/ziwei75/reporterNet_new/data/atac_starr/dna/fragment_100_500/dna_merged.bw
rna_bigwig=/scratch/users/ziwei75/reporterNet_new/data/atac_starr/rna/fragment_100_500/rna_merged.bw
interpretation_dir=$output_dir/interpretation/
modisco_link=${MODISCO_URL}/atac_starr/five_fold_models_with_dnapeaks/interpretation/models_fold${fold}_modisco/report/
modisco_dir=$interpretation_dir/models_fold${fold}_modisco
mkdir -p $output_dir
mkdir -p $modisco_dir

reporterNet-train \
   --assay_type 'starr' \
   --output_prefix "$output_dir/model_fold${fold}" \
   --fold "$fold_json" \
   --input_seq_len 500 \
   --rna_peak "$rna_peak" \
   --dna_peak "$dna_peak" \
   --rna_nonpeak "$rna_nonpeak" \
   --dna_bigwig "$dna_bigwig" \
   --rna_bigwig "$rna_bigwig" \
   --bw_output_size 100 \
   --dilation_rates "2,4,8,16,32,32,32,32" \
   --dropout_rate 0.1 \
   --learning_rate 5e-4 \
   --max_jitter 50 \
   --rna_nonpeak_ratio "${negative_ratio}" \
   --batch_size 256 \
   --genome "$REF_DIR/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta" \
   --dna_factor 7.6 \
   --conv1_kernel_size 7 \
   --dna_peak_ratio ${dnapeak_ratio} \

reporterNet-eval \
    --assay_type 'starr' \
    --model_path "$output_dir/model_fold${fold}.h5" \
    --fold "$fold_json" \
    --input_seq_len 500 \
    --rna_peak "$rna_peak" \
    --rna_nonpeak "$rna_nonpeak" \
    --dna_bigwig "$dna_bigwig" \
    --rna_bigwig "$rna_bigwig" \
    --bw_output_size 100 \
    --genome "$REF_DIR/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta" \
    --output_prefix "$output_dir/model_fold${fold}_predictions" \
    --reverse_complement True \
    --dna_factor 7.6

mkdir -p "$interpretation_dir"
reporterNet-interpret \
  --reference_genome "$REF_DIR/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta" \
  --input_seq_len 500 \
  --model "$output_dir/model_fold${fold}.h5" \
  --bed_file "$rna_peak" \
  --output_prefix "$interpretation_dir/fold${fold}" \
  --input_format peak

modisco motifs -i "$interpretation_dir/fold${fold}.shap_scores.h5" -t 20 -g 5 -n 50000 -w 500 -o "$modisco_dir/modisco_results.h5"
modisco report -i "$modisco_dir/modisco_results.h5" -o "$modisco_dir/report/" -s "$modisco_link" -m $REF_DIR/motifs.meme.txt