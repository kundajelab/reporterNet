#!/bin/bash
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --mem=256GB
#SBATCH --partition=akundaje,normal

PROJECT_ROOT=$(python -c "from reporterNet.utils.paths import PROJECT_ROOT; print(PROJECT_ROOT)")
DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
OUTPUT_DIR=$(python -c "from reporterNet.utils.paths import OUTPUT_DIR; print(OUTPUT_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")

model_dir=$OUTPUT_DIR/models/wgs_starr/five_fold_models/
output_dir=${model_dir}/atac_dnase_peak_interpretation/
mkdir -p ${output_dir}
# python ${PROJECT_ROOT}/reporterNet/utils/merge_atac_and_dnase_shap.py \
#   --atac-dir ${model_dir}/atac_peak_interpretation \
#   --dnase-dir ${model_dir}/dnase_peak_interpretation \
#   --final-output-dir ${output_dir} \
#   --peak-index-file $DATA_DIR/atac/k562/atac_peak_index.npy \
#   --stride 250 \
#   --num-segments 9 \
#   --segment-length 500 \
#   --slice-start 125 \
#   --slice-length 2114 \
#   --num-splits 10 \
#   --num-folds 5

modisco_dir=${output_dir}/modisco/
mkdir -p $modisco_dir
# modisco motifs -i "$output_dir/seq_contrib.counts.fold_mean.atac_and_dnase_peak.h5" -n 50000 -w 500 -o "$modisco_dir/modisco_results.h5"
# modisco report -i "$modisco_dir/modisco_results.h5" -o "$modisco_dir/report/" -m $REF_DIR/motifs.meme.txt

modisco motifs -i "$output_dir/seq_contrib.counts.fold_mean.atac_and_dnase_peak.h5" -n 1000000 -w 500 -o "$modisco_dir/modisco_results.1mseqlet.h5"
modisco report -i "$modisco_dir/modisco_results.1mseqlet.h5" -o "$modisco_dir/1mseqlet_report/" -m $REF_DIR/motifs.meme.txt
