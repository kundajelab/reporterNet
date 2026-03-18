#!/bin/bash
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --mem=128GB
#SBATCH --partition=akundaje,gpu,owners

DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")
OUTPUT_DIR=$(python -c "from reporterNet.utils.paths import OUTPUT_DIR; print(OUTPUT_DIR)")

peak=$DATA_DIR/atac/k562/atac_and_dnase_peak_new.bed
shap_dir=$OUTPUT_DIR/models/atac_starr/five_fold_models/atac_dnase_peak_interpretation/
shap=$shap_dir/seq_contrib.counts.fold_mean.atac_and_dnase_peak.h5

python ../../../reporterNet/utils/write_bw.py -p $peak \
                -s $shap \
                -g $REF_DIR/hg38/GRCh38_EBV.chrom.sizes.tsv \
                -o $shap_dir/seq_contrib.counts.fold_mean.atac_and_dnase_peak.bw \
                -w 2114