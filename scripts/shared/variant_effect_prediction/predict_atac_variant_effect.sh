#!/bin/bash
#!/bin/bash
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=512GB
#SBATCH --partition=akundaje,owners,gpu
#SBATCH --constraint="GPU_GEN:VLT|GPU_GEN:AMP|GPU_GEN:LOV"
module load cuda/11.2.0 
module load cudnn/8.1.1.33
module load pango
module load system cairo

fold=$1
list=../../../outputs/shared/variant_effect/blood.traits.gwas.benchmarking.formatted.tsv
genome=../../../references/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta
sizes=../../../references/hg38/GRCh38_EBV.chrom.sizes.tsv
model=../../../data/atac/k562/fold_${fold}/model.chrombpnet_nobias.fold_${fold}.ENCSR868FGK.h5
out_dir=../../../outputs/shared/variant_effect/atac/
echo $out_dir
mkdir -p $out_dir
out_prefix=$out_dir/fold${fold}_variants
python ../../../../variant_scoring/variant-scorer/src/variant_scoring.py -l $list \
        -g $genome \
        -s $sizes \
        -m $model \
        --schema chrombpnet \
        -o $out_prefix \
        --total_shuf 1000000

