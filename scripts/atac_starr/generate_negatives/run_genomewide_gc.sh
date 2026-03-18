#!/bin/bash
#!/bin/bash
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH --mem=256GB
#SBATCH --partition=akundaje,normal
#SBATCH --cpus-per-task=16
DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")
RNA_DIR=$DATA_DIR/atac_starr/rna/fragment_100_500
DNA_DIR=$DATA_DIR/atac_starr/dna/fragment_100_500

inputlen=500
stride=100
count_threshold=1000
bw_output_size=100
genome=$REF_DIR/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta
genomewide_gc=$REF_DIR/hg38/genomewide_gc/genomewide_gc_hg38_stride_${stride}_inputlen_${inputlen}
chrom_size=$REF_DIR/hg38/GRCh38_EBV.chrom.sizes.tsv
dna_bw=$DNA_DIR/dna_merged.bw
output_prefix=$RNA_DIR/negatives/genomewide_gc_hg38_stride_${stride}_inputlen_${inputlen}_output${bw_output_size}
mkdir -p $(dirname $output_prefix)
python get_genomewide_gc_buckets.py --genome $genome --output_prefix $genomewide_gc --inputlen $inputlen --stride $stride
python filter_genomewide_gc_bin_by_counts.py --genomewide_gc $genomewide_gc.bed \
                                        --chrom_sizes $chrom_size \
                                       --inputlen $inputlen --stride $stride \
                                       --count_threshold $count_threshold \
                                       --dna_bw $dna_bw \
                                       --output_prefix $output_prefix \
	                                   --bw_output_size $bw_output_size \
