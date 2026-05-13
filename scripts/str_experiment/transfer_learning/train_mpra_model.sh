#!/bin/bash
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=128GB
#SBATCH --partition=akundaje,gpu,owners
#SBATCH -C GPU_MEM:16GB|GPU_MEM:80GB

DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
OUTPUT_DIR=$(python -c "from reporterNet.utils.paths import OUTPUT_DIR; print(OUTPUT_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")

module load cuda/11.2.0 
module load cudnn/8.1.1.33

fold_number=$1
output_dir=$OUTPUT_DIR/str_experiments/transfer_learning/mpra_deep_perturbation_exp_with_upsample/
mkdir -p $output_dir
reporterNet-train \
    --assay_type 'mpra' \
    --mpra_table $DATA_DIR/str_colab/mpra_deep_perturbation_exp_seq_formatted.tsv \
    --fold $REF_DIR/splits/fold_${fold_number}.json \
    --input_seq_len 1168 \
    --num_filters 512 \
    --num_dilation_layers 8 \
    --batch_size 256 \
    --dilation_rates "2,4,8,16,32,32,32,32" \
    --learning_rate 5e-4 \
    --activity_column 'value_all_log2' \
    --positive_upsample_factor 2 \
    --positive_threshold 0 \
    --negative_threshold -1 \
    --negative_upsample_factor 2 \
    --patience 8 \
    --max_epochs 80 \
    --output_prefix $output_dir/mpra_fold${fold_number}_model \
    --conv1_kernel_size 21 \
    --transfer_learning \
    --transfer_model $OUTPUT_DIR/str_experiments/chrombpnet_models/hek293/pretrained_bias_model/fold${fold_number}/models/chrombpnet_nobias.h5


reporterNet-eval \
    --assay_type 'mpra' \
    --mpra_table $DATA_DIR/str_colab/mpra_deep_perturbation_exp_seq_formatted.tsv \
    --input_seq_len 1168 \
    --model $output_dir/mpra_fold${fold_number}_model.h5 \
    --fold $REF_DIR/splits/fold_${fold_number}.json \
    --batch_size 256 \
    --output_prefix $output_dir/mpra_fold${fold_number} \
    --reverse_complement True \
    --activity_column 'value_all_log2' \
