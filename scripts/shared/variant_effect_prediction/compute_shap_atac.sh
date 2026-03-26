#!/bin/bash
#!/bin/bash
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=40GB
#SBATCH --partition=akundaje,owners
module load cuda/11.2.0 
module load cudnn/8.1.1.33
module load pango
module load system cairo

fold=$1
list=../../../outputs/shared/variant_effect/significant_variants/all_significant_variants.tsv
genome=../../../references/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta
sizes=../../../references/hg38/GRCh38_EBV.chrom.sizes.tsv
model=../../../data/atac/k562/fold_${fold}/model.chrombpnet_nobias.fold_${fold}.ENCSR868FGK.h5
out_prefix=../../../outputs/shared/variant_effect/variant_shap/atac_fold${fold}_significant_variants

python ../../../../variant_scoring/variant-scorer/src/variant_shap.py -l $list \
        -g $genome \
        -s $sizes \
        -m $model \
        --schema chrombpnet \
        --shap_type counts profile \
        -o $out_prefix \
