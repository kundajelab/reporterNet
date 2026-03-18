#!/bin/bash
module load biology samtools

DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")

echo $DATA_DIR
echo $REF_DIR

RNA_DIR=$DATA_DIR/wgs_starr/rna/

for sample in ENCFF058NAC ENCFF294XNE ENCFF692WJN
do 
    bam_file=$RNA_DIR/$sample.bam
    sbatch ./process_data.sh -bam_file=$bam_file \
		  -out_dir=$RNA_DIR \
		  -dedup=false \
		  -fragment_min=250 \
		  -fragment_max=500 \
		  -chromo_sizes=$REF_DIR/hg38/GRCh38_EBV.chrom.sizes.tsv
done


DNA_DIR=$DATA_DIR/wgs_starr/dna/

for sample in ENCFF778LRW
do 
    bam_file=$DNA_DIR/$sample.bam

    sbatch ./process_data.sh -bam_file=$bam_file \
        -out_dir=$DNA_DIR \
        -dedup=false \
        -fragment_min=250 \
        -fragment_max=500 \
	    -chromo_sizes=$REF_DIR/hg38/GRCh38_EBV.chrom.sizes.tsv
done
