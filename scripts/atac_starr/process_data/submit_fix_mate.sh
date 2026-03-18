#!/bin/bash
DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")

RNA_DIR=$DATA_DIR/atac_starr/rna/
for sample in ENCFF075YJU  ENCFF160UNS  ENCFF385LFG  ENCFF945GYB
do 
    bam_file=$RNA_DIR/$sample.bam
    sorted_bam_file=$RNA_DIR/$sample.sorted.bam
    fixed_bam_file=$RNA_DIR/$sample.fixed.bam
    sbatch ./fix_mate.sh $bam_file $sorted_bam_file $fixed_bam_file
done

DNA_DIR=$DATA_DIR/atac_starr/dna/

for sample in ENCFF196TXI  ENCFF316OHL  ENCFF478GKG  ENCFF725SGW  ENCFF841YXB  ENCFF854NAY
do 
    bam_file=$DNA_DIR/$sample.bam
    sorted_bam_file=$DNA_DIR/$sample.sorted.bam
    fixed_bam_file=$DNA_DIR/$sample.fixed.bam
    sbatch ./fix_mate.sh $bam_file $sorted_bam_file $fixed_bam_file
done