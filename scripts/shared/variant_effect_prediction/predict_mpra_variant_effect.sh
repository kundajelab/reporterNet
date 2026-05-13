#!/bin/bash
#!/bin/bash
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=40GB
#SBATCH --partition=akundaje,owners,gpu
#SBATCH --constraint="GPU_GEN:VLT|GPU_GEN:AMP|GPU_GEN:LOV"
module load cuda/11.2.0 
module load cudnn/8.1.1.33
module load pango
module load system cairo

DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
OUTPUT_DIR=$(python -c "from reporterNet.utils.paths import OUTPUT_DIR; print(OUTPUT_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")

fold=$1
list=$OUTPUT_DIR/shared/variant_effect/blood.traits.gwas.benchmarking.formatted.tsv
genome=$REF_DIR/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta
sizes=$REF_DIR/hg38/GRCh38_EBV.chrom.sizes.tsv
model=$OUTPUT_DIR/models/mpra/five_fold_models/mpra_fold${fold}_model.h5
mkdir -p $OUTPUT_DIR/shared/variant_effect/mpra/
out_prefix=$OUTPUT_DIR/shared/variant_effect/mpra/fold${fold}_variants
python ../../../reporterNet/evaluation/variant_scoring/variant_scoring.py -l $list \
        -g $genome \
        -s $sizes \
        -m $model \
        --schema chrombpnet \
        -o $out_prefix \
        --total_shuf 1000000 \
        --upstream 'GTACGGGAGGTATTGGACAGGCCGCAATAAAATATCTTTATTTTCATTACATCTGTGTGTTGGTTTTTTGTGTGAATCGATAGTACTAACATACGCTCTCCATCAAAACAAAACGAAACAAAACAAACTAGCAAAATAGGCTGTCCCCAGTGCAAGTGCAGGTGCCAGAACATTTCTCTGGCCTAACTGGCCGCTTGACG' \
        --downstream 'CACTGCGGCTCCTGCGATCTAACTGGCCGGTACCTGAGCTCGCTAGCCTCGAGGATATCAAGATCTGGCCTCGGCGGCCAAGCTTAGACACTAGAGGGTATATAATGGAAGCTCGACTTCCAGCTTGGCAATCCGGTACTGTTGGTAAAGCCACCATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATC' \
