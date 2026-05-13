#!/bin/bash
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=256GB
#SBATCH --partition=akundaje,owners,gpu

module load cuda/11.2.0 
module load cudnn/8.1.1.33

DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
OUTPUT_DIR=$(python -c "from reporterNet.utils.paths import OUTPUT_DIR; print(OUTPUT_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")

echo $DATA_DIR
echo $OUTPUT_DIR
echo $REF_DIR

fold_number=$1
OUTPUT_DIR=$OUTPUT_DIR/str_experiments/train_scratch/mpra_hstr2_exp_with_upsample/
mkdir -p $OUTPUT_DIR/interpretation/
echo $OUTPUT_DIR
reporterNet-interpret --reference_genome $REF_DIR/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta \
    --input_seq_len 1168 \
    --bed_file $DATA_DIR/str_colab/hSTR2_training_matrix_with_coordinates.tsv \
    --output_prefix $OUTPUT_DIR/interpretation/fold${fold_number} \
    --input_format mpra_df \
    --sequence_column sequence \
    --model $OUTPUT_DIR/mpra_fold${fold_number}_model.h5 \
