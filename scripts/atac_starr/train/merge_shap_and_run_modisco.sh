#!/bin/bash
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --mem=128GB
#SBATCH --partition=akundaje,normal

module load cuda/11.2.0 
module load cudnn/8.1.1.33

DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")
OUTPUT_DIR=$(python -c "from reporterNet.utils.paths import OUTPUT_DIR; print(OUTPUT_DIR)")

OUTPUT_DIR=$(python -c "from reporterNet.utils.paths import OUTPUT_DIR; print(OUTPUT_DIR)")
RNA_DIR=$DATA_DIR/atac_starr/rna/fragment_100_500
DNA_DIR=$DATA_DIR/atac_starr/dna/fragment_100_500

pval=-4
shap_dir=$OUTPUT_DIR/models/atac_starr/five_fold_models_with_dnapeaks/interpretation/

python ../../../reporterNet/utils/average_shap.py -l $shap_dir/fold0.shap_scores.h5 $shap_dir/fold1.shap_scores.h5 $shap_dir/fold2.shap_scores.h5 $shap_dir/fold3.shap_scores.h5 $shap_dir/fold4.shap_scores.h5 \
                            -o $shap_dir/averaged.shap_scores.h5

modisco_link=${MODISCO_URL}/atac_starr/five_fold_models_with_dnapeaks/interpretation/averaged_modisco/report/
echo $modisco_link
modisco_dir=$shap_dir/averaged_modisco
mkdir -p $modisco_dir
echo $modisco_dir
echo "modisco motifs -i $shap_dir/averaged.shap_scores.h5 -t 20 -g 5 -n 50000 -w 500 -o $modisco_dir/modisco_results.h5"
modisco motifs -i $shap_dir/averaged.shap_scores.h5 -t 20 -g 5 -n 50000 -w 500 -o $modisco_dir/modisco_results.h5
modisco report -i $modisco_dir/modisco_results.h5 -o $modisco_dir/report/ -s $modisco_link -m $REF_DIR/motifs.meme.txt
