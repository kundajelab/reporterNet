#!/bin/bash
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=128GB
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
num_samples=$2
OUTPUT_DIR=$OUTPUT_DIR/models/mpra/subsampled_experiments_transfer_learning_v2/subsampled_${num_samples}
mkdir -p $OUTPUT_DIR
reporterNet-train --assay_type 'mpra' \
    --mpra_table $DATA_DIR/mpra/subsample/mpra_subsampled_${num_samples}.tsv \
    --fold $REF_DIR/splits/fold_${fold_number}.json \
    --input_seq_len 600 \
    --num_filters 512 \
    --num_dilation_layers 8 \
    --batch_size 256 \
    --upstream 'GTACGGGAGGTATTGGACAGGCCGCAATAAAATATCTTTATTTTCATTACATCTGTGTGTTGGTTTTTTGTGTGAATCGATAGTACTAACATACGCTCTCCATCAAAACAAAACGAAACAAAACAAACTAGCAAAATAGGCTGTCCCCAGTGCAAGTGCAGGTGCCAGAACATTTCTCTGGCCTAACTGGCCGCTTGACG' \
    --downstream 'CACTGCGGCTCCTGCGATCTAACTGGCCGGTACCTGAGCTCGCTAGCCTCGAGGATATCAAGATCTGGCCTCGGCGGCCAAGCTTAGACACTAGAGGGTATATAATGGAAGCTCGACTTCCAGCTTGGCAATCCGGTACTGTTGGTAAAGCCACCATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATC' \
    --dilation_rates "2,4,8,16,32,32,32,32" \
    --dropout_rate 0.1 \
    --learning_rate 5e-4 \
    --activity_column 'K562_log2FC' \
    --patience 8 \
    --max_epochs 80 \
    --conv1_kernel_size 21 \
    --output_prefix $OUTPUT_DIR/mpra_fold${fold_number}_model \
    --transfer_learning \
    --transfer_model $DATA_DIR/atac/k562/fold_${fold_number}/model.chrombpnet_nobias.fold_${fold_number}.ENCSR868FGK.h5


reporterNet-eval --assay_type 'mpra' \
    --mpra_table $DATA_DIR/mpra/subsample/mpra_subsampled_${num_samples}.tsv \
    --input_seq_len 600 \
    --model $OUTPUT_DIR/mpra_fold${fold_number}_model.h5 \
    --fold $REF_DIR/splits/fold_${fold_number}.json \
    --batch_size 256 \
    --output_prefix $OUTPUT_DIR/mpra_fold${fold_number} \
    --reverse_complement True \
    --activity_column 'K562_log2FC' \
    --upstream 'GTACGGGAGGTATTGGACAGGCCGCAATAAAATATCTTTATTTTCATTACATCTGTGTGTTGGTTTTTTGTGTGAATCGATAGTACTAACATACGCTCTCCATCAAAACAAAACGAAACAAAACAAACTAGCAAAATAGGCTGTCCCCAGTGCAAGTGCAGGTGCCAGAACATTTCTCTGGCCTAACTGGCCGCTTGACG' \
    --downstream 'CACTGCGGCTCCTGCGATCTAACTGGCCGGTACCTGAGCTCGCTAGCCTCGAGGATATCAAGATCTGGCCTCGGCGGCCAAGCTTAGACACTAGAGGGTATATAATGGAAGCTCGACTTCCAGCTTGGCAATCCGGTACTGTTGGTAAAGCCACCATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATC' \
