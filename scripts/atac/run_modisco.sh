#!/bin/bash
#SBATCH --time=128:00:00
#SBATCH --ntasks=1
#SBATCH --mem=256G
#SBATCH --partition=akundaje

DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
OUTPUT_DIR=$(python -c "from reporterNet.utils.paths import OUTPUT_DIR; print(OUTPUT_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")

# shap_dir=$DATA_DIR/atac/k562/interpretation_atac_and_dnase_peak/
# modisco_dir=$DATA_DIR/atac/k562/interpretation_atac_and_dnase_peak/modisco/

# echo $modisco_dir
# mkdir -p $modisco_dir
# echo "modisco motifs -i $shap_dir/seq_contrib.counts.fold_mean.atac_and_dnase_peak.h5 -n 1000000 -w 500 -o $modisco_dir/modisco_results.h5"
# modisco motifs -i $shap_dir/seq_contrib.counts.fold_mean.atac_and_dnase_peak.h5 -n 1000000 -w 500 -o $modisco_dir/modisco_results.h5
# modisco report -i $modisco_dir/modisco_results.h5 -o $modisco_dir/report/ -m $REF_DIR/motifs.meme.txt


shap_dir=$DATA_DIR/atac/k562/interpretation_atac_and_dnase_peak/
modisco_dir=$DATA_DIR/atac/k562/interpretation_atac_and_dnase_peak/modisco_profile/

echo $modisco_dir
mkdir -p $modisco_dir
echo "modisco motifs -i $shap_dir/seq_contrib.profile.fold_mean.atac_and_dnase_peak.h5 -n 1000000 -w 500 -o $modisco_dir/profile_modisco_results.h5"
modisco motifs -i $shap_dir/seq_contrib.profile.fold_mean.atac_and_dnase_peak.h5 -n 1000000 -w 500 -o $modisco_dir/profile_modisco_results.h5
modisco report -i $modisco_dir/profile_modisco_results.h5 -o $modisco_dir/report_profile/ -m $REF_DIR/motifs.meme.txt