#!/bin/sh
DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")

RNA_DIR=$DATA_DIR/atac_starr/rna/
fragment_min=100
fragment_max=300
RNA_OUTDIR=$RNA_DIR/fragment_${fragment_min}_${fragment_max}/
sbatch ./merge_bigwig.sh -chromo_sizes=$REF_DIR/hg38/GRCh38_EBV.chrom.sizes.tsv \
		-bigwig_list=ENCFF075YJU.fixed.bw,ENCFF160UNS.fixed.bw,ENCFF385LFG.fixed.bw,ENCFF945GYB.fixed.bw \
		-bigwig_dir=$RNA_OUTDIR \
		-bigwig_merged=rna_merged.bw

DNA_DIR=$DATA_DIR/atac_starr/dna/
DNA_OUTDIR=$DNA_DIR/fragment_${fragment_min}_${fragment_max}/

sbatch ./merge_bigwig.sh -chromo_sizes=$REF_DIR/hg38/GRCh38_EBV.chrom.sizes.tsv \
		-bigwig_list=ENCFF196TXI.fixed.bw,ENCFF316OHL.fixed.bw,ENCFF478GKG.fixed.bw,ENCFF725SGW.fixed.bw,ENCFF841YXB.fixed.bw,ENCFF854NAY.fixed.bw \
		-bigwig_dir=$DNA_OUTDIR \
		-bigwig_merged=dna_merged.bw