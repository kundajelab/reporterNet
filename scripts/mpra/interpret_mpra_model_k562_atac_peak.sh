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
split_number=$2
MODEL_DIR=$OUTPUT_DIR/models/mpra/five_fold_models/
OUTPUT_DIR=$OUTPUT_DIR/models/mpra/five_fold_models/
mkdir -p $OUTPUT_DIR/atac_peak_interpretation
reporterNet-interpret --reference_genome $REF_DIR/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta \
    --input_seq_len 600 \
    --model $MODEL_DIR/mpra_fold${fold_number}_model.h5 \
    --bed_file $DATA_DIR/atac/k562/mpra_interpretation_regions/mpra_interpretation_regions_split${split_number}.tsv \
    --output_prefix $OUTPUT_DIR/atac_peak_interpretation/fold${fold_number}_split${split_number} \
    --upstream 'GTACGGGAGGTATTGGACAGGCCGCAATAAAATATCTTTATTTTCATTACATCTGTGTGTTGGTTTTTTGTGTGAATCGATAGTACTAACATACGCTCTCCATCAAAACAAAACGAAACAAAACAAACTAGCAAAATAGGCTGTCCCCAGTGCAAGTGCAGGTGCCAGAACATTTCTCTGGCCTAACTGGCCGCTTGACG' \
    --downstream 'CACTGCGGCTCCTGCGATCTAACTGGCCGGTACCTGAGCTCGCTAGCCTCGAGGATATCAAGATCTGGCCTCGGCGGCCAAGCTTAGACACTAGAGGGTATATAATGGAAGCTCGACTTCCAGCTTGGCAATCCGGTACTGTTGGTAAAGCCACCATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATC' \
