#!/bin/bash
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=60GB
#SBATCH --partition=akundaje,owners,gpu
#module load cuda/11.2.0 
#module load cudnn/8.1.1.33


module load system pango
module load system cairo

lambda=$1
shap_dir=../../../outputs/shared/variant_effect/dnase/
output_dir=$shap_dir/motif_calling/lambda_$lambda
shap_file=$shap_dir/dnase.merged.variant_shap.h5
shap_npz=${output_dir}/shap.npz
mc_modisco=../../../outputs/shared/motif_compendium/motif_collection_by_leiden_09_avg.h5
mkdir -p $output_dir/
echo $output_dir

finemo extract-regions-chrombpnet-h5 -c $shap_file -o $shap_npz -w 100

finemo call-hits --batch-size 512 -r $shap_npz -m $mc_modisco -l ${lambda} -o $output_dir/

finemo collapse-hits -i $output_dir/hits_unique.tsv \
                        -o  $output_dir/hits_unique_collapsed.tsv
