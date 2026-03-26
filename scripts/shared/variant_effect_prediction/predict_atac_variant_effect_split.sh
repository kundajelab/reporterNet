#!/bin/bash
#!/bin/bash
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=256GB
#SBATCH --partition=akundaje,owners,gpu
module load cuda/11.2.0 
module load cudnn/8.1.1.33
module load pango
module load system cairo

fold=$1
split=$2
list=../../../outputs/shared/variant_effect/split_variant_files/variant_split${split}.tsv
genome=../../../references/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta
sizes=../../../references/hg38/GRCh38_EBV.chrom.sizes.tsv
model=../../../data/atac/k562/fold_${fold}/model.chrombpnet_nobias.fold_${fold}.ENCSR868FGK.h5
out_dir=../../../outputs/shared/variant_effect/atac/split_variant_effects/
echo $out_dir
mkdir -p $out_dir
out_prefix=$out_dir/fold_${fold}_split_${split}
python ../../../../variant_scoring/variant-scorer/src/variant_scoring.py -l $list \
        -g $genome \
        -s $sizes \
        -m $model \
        --schema chrombpnet \
        -o $out_prefix \
        --total_shuf 100

