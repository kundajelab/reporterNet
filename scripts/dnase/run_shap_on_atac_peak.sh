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
split=$2
model=${DATA_DIR}/dnase/fold_${fold}/model.chrombpnet_nobias.fold_${fold}.ENCSR000EOT.h5
region=${DATA_DIR}/atac/k562/atac_interpretation_regions/atac_interpretation_regions_split${split}.tsv
output_prefix=${DATA_DIR}/dnase/interpretation_on_atac_peak/fold_${fold}/fold${fold}_split${split}

mkdir -p ${DATA_DIR}/dnase/interpretation_on_atac_peak/fold_${fold}/
chrombpnet contribs_bw -m $model -r $region -g ${REF_DIR}/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta -c ${REF_DIR}/hg38/GRCh38_EBV.chrom.sizes.tsv -op $output_prefix --profile-or-counts {counts,profile} 
