#!/bin/bash
#SBATCH --time=128:00:00
#SBATCH --ntasks=1
#SBATCH --mem=256GB
#SBATCH --partition=akundaje

REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")
library=$1
output_dir=../../../outputs/str_experiments/chrombpnet_models/interpretations/$library/
modisco_dir=${output_dir}/modisco/
mkdir -p ${modisco_dir}
#modisco motifs -i "$output_dir/average_shap_scores.h5" -n 50000 -w 200 -o "$modisco_dir/modisco_results.h5"
modisco report -i "$modisco_dir/modisco_results.h5" -o "$modisco_dir/report/" -m $REF_DIR/motifs.meme.txt
