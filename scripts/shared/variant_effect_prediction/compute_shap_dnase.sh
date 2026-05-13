#!/bin/bash
#!/bin/bash
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=60GB
#SBATCH --partition=akundaje,owners,gpu
#SBATCH --constraint="GPU_GEN:VLT|GPU_GEN:AMP|GPU_GEN:LOV"
module load cuda/11.2.0 
module load cudnn/8.1.1.33
module load pango
module load system cairo

fold=$1
split_number=$2
list=../../../outputs/shared/variant_effect/significant_variants/split_variant_files/variant_split${split_number}.tsv
genome=../../../references/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta
sizes=../../../references/hg38/GRCh38_EBV.chrom.sizes.tsv
model=../../../data/dnase/fold_${fold}/model.chrombpnet_nobias.fold_${fold}.ENCSR000EOT.h5
out_prefix=../../../outputs/shared/variant_effect/variant_shap/dnase_fold${fold}_significant_variants_split${split_number}

python ../../../../variant_scoring/variant-scorer/src/variant_shap.py -l $list \
        -g $genome \
        -s $sizes \
        -m $model \
        --schema chrombpnet \
        --shap_type profile \
        -o $out_prefix \
