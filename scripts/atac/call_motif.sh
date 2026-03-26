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
shap_dir=../../data/atac/k562/interpretation_atac_and_dnase_peak/
shap_file=$shap_dir/seq_contrib.counts.fold_mean.atac_and_dnase_peak.h5
output_dir=../../data/atac/k562/interpretation_atac_and_dnase_peak/motif_calling/lambda_$lambda
individual_modisco_file=../../data/atac/k562/interpretation_atac_and_dnase_peak/modisco/modisco_results.h5
peak_file=../../data/atac/k562/atac_and_dnase_peak_new.bed
shap_npz=${output_dir}/individual_modisco/shap.npz
mc_modisco=../../outputs/shared/motif_compendium/motif_collection_by_leiden_09_avg.h5
echo $output_dir

mkdir -p $output_dir/individual_modisco/
finemo extract-regions-chrombpnet-h5 -c $shap_file -o $shap_npz -p $peak_file -w 500

finemo call-hits --batch-size 1000 -r $shap_npz -m $individual_modisco_file -l ${lambda} -o $output_dir/individual_modisco/
echo "Done with individual modisco, now calling motif compendium"

mkdir -p $output_dir/clustered_mc/

finemo call-hits --batch-size 512 -r $shap_npz -m $mc_modisco -l ${lambda} -o $output_dir/clustered_mc/

echo "Done with motif compendium, now collapsing hits"

# finemo report -r $shap_npz -H $output_dir/individual_modisco/ -m $individual_modisco_file -o $output_dir/individual_modisco/ -W 500 

# finemo report -r $shap_npz -H $output_dir/clustered_mc/ -m $mc_modisco -o $output_dir/clustered_mc/ -W 500 

finemo collapse-hits -i $output_dir/individual_modisco/hits_unique.tsv \
                        -o  $output_dir/individual_modisco/hits_unique_collapsed.tsv

echo "Done with collapsing individual modisco hits, now collapsing motif compendium hits"

finemo collapse-hits -i $output_dir/clustered_mc/hits_unique.tsv \
                        -o  $output_dir/clustered_mc/hits_unique_collapsed.tsv

echo "Done with collapsing motif compendium hits, now annotating peaks with hits"