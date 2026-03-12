#!/bin/bash
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=128GB
#SBATCH --partition=akundaje,owners,gpu
#SBATCH -C "GPU_CC:8.0|GPU_CC:8.9"

module load cuda/11.2.0 
module load cudnn/8.1.1.33

DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
OUTPUT_DIR=$(python -c "from reporterNet.utils.paths import OUTPUT_DIR; print(OUTPUT_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")

echo $DATA_DIR
echo $OUTPUT_DIR
echo $REF_DIR

fold_number=$1
OUTPUT_DIR=$OUTPUT_DIR/models/mpra/five_fold_models_old/
reporterNet-train --assay_type 'mpra' \
    --mpra_table $DATA_DIR/mpra/41586_2024_8070_MOESM4_ESM.txt \
    --fold $REF_DIR/splits/fold_${fold_number}.json \
    --input_seq_len 600 \
    --num_filters 512 \
    --num_dilation_layers 8 \
    --batch_size 256 \
    --upstream 'GTACGGGAGGTATTGGACAGGCCGCAATAAAATATCTTTATTTTCATTACATCTGTGTGTTGGTTTTTTGTGTGAATCGATAGTACTAACATACGCTCTCCATCAAAACAAAACGAAACAAAACAAACTAGCAAAATAGGCTGTCCCCAGTGCAAGTGCAGGTGCCAGAACATTTCTCTGGCCTAACTGGCCGCTTGACG' \
    --downstream 'CACTGCGGCTCCTGCGATCTAACTGGCCGGTACCTGAGCTCGCTAGCCTCGAGGATATCAAGATCTGGCCTCGGCGGCCAAGCTTAGACACTAGAGGGTATATAATGGAAGCTCGACTTCCAGCTTGGCAATCCGGTACTGTTGGTAAAGCCACCATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATC' \
    --dilation_rates "2,4,8,16,32,32,32,32" \
    --dropout_rate "0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1" \
    --learning_rate 5e-4 \
    --activity_column 'K562_log2FC' \
    --positive_upsample_factor 2 \
    --positive_threshold 0.5 \
    --negative_threshold -0.5 \
    --patience 8 \
    --max_epochs 80 \
    --conv1_kernel_size 7 \
    --output_prefix $OUTPUT_DIR/mpra_fold${fold_number}_model

reporterNet-eval --assay_type 'mpra' \
    --mpra_table $DATA_DIR/mpra/41586_2024_8070_MOESM4_ESM.txt \
    --input_seq_len 600 \
    --model $OUTPUT_DIR/mpra_fold${fold_number}_model.h5 \
    --fold $REF_DIR/splits/fold_${fold_number}.json \
    --batch_size 256 \
    --output_prefix $OUTPUT_DIR/mpra_fold${fold_number} \
    --reverse_complement True \
    --activity_column 'K562_log2FC' \
    --upstream 'GTACGGGAGGTATTGGACAGGCCGCAATAAAATATCTTTATTTTCATTACATCTGTGTGTTGGTTTTTTGTGTGAATCGATAGTACTAACATACGCTCTCCATCAAAACAAAACGAAACAAAACAAACTAGCAAAATAGGCTGTCCCCAGTGCAAGTGCAGGTGCCAGAACATTTCTCTGGCCTAACTGGCCGCTTGACG' \
    --downstream 'CACTGCGGCTCCTGCGATCTAACTGGCCGGTACCTGAGCTCGCTAGCCTCGAGGATATCAAGATCTGGCCTCGGCGGCCAAGCTTAGACACTAGAGGGTATATAATGGAAGCTCGACTTCCAGCTTGGCAATCCGGTACTGTTGGTAAAGCCACCATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATC' \
