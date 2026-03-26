#!/bin/bash
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=128GB
#SBATCH --partition=akundaje,owners,gpu


DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
OUTPUT_DIR=$(python -c "from reporterNet.utils.paths import OUTPUT_DIR; print(OUTPUT_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")

module load cuda/11.2.0 
module load cudnn/8.1.1.33
fold=$1
model=${DATA_DIR}/atac/k562/fold_${fold}/model.chrombpnet_nobias.fold_${fold}.ENCSR868FGK.h5
region=${DATA_DIR}/dnase/dnase_peak_nonoverlap_atac.bed
output_prefix=${DATA_DIR}/atac/k562/interpretation_on_dnase_peak/fold_${fold}

mkdir -p ${DATA_DIR}/atac/k562/interpretation_on_dnase_peak/
chrombpnet contribs_bw -m $model -r $region -g ${REF_DIR}/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta -c ${REF_DIR}/hg38/GRCh38_EBV.chrom.sizes.tsv -op $output_prefix --profile-or-counts {counts,profile} 
