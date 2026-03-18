#!/bin/bash
module load biology samtools

DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")

echo $DATA_DIR
echo $REF_DIR

RNA_DIR=$DATA_DIR/atac_starr/rna/
fragment_min=100
fragment_max=300
RNA_OUTDIR=$RNA_DIR/fragment_${fragment_min}_${fragment_max}/
for sample in ENCFF075YJU  ENCFF160UNS  ENCFF385LFG  ENCFF945GYB
do 
    bam_file=$RNA_DIR/$sample.fixed.bam
    sbatch ./process_data.sh -bam_file=$bam_file \
		  -out_dir=$RNA_OUTDIR \
		  -dedup=true \
		  -fragment_min=$fragment_min \
		  -fragment_max=$fragment_max \
		  -chromo_sizes=$REF_DIR/hg38/GRCh38_EBV.chrom.sizes.tsv
done


DNA_DIR=$DATA_DIR/atac_starr/dna/
DNA_OUTDIR=$DNA_DIR/fragment_${fragment_min}_${fragment_max}/
for sample in ENCFF196TXI  ENCFF316OHL  ENCFF478GKG  ENCFF725SGW  ENCFF841YXB  ENCFF854NAY
do 
    bam_file=$DNA_DIR/$sample.fixed.bam
    sbatch ./process_data.sh -bam_file=$bam_file \
        -out_dir=$DNA_OUTDIR \
        -dedup=true \
        -fragment_min=$fragment_min \
        -fragment_max=$fragment_max \
	    -chromo_sizes=$REF_DIR/hg38/GRCh38_EBV.chrom.sizes.tsv
done
