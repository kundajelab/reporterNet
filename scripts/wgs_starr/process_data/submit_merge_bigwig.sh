#!/bin/sh
DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")

RNA_DIR=$DATA_DIR/wgs_starr/rna/
sbatch ./merge_bigwig.sh -chromo_sizes=$REF_DIR/hg38/GRCh38_EBV.chrom.sizes.tsv \
		-bigwig_list=ENCFF058NAC.bw,ENCFF692WJN.bw,ENCFF294XNE.bw \
		-bigwig_dir=$RNA_DIR \
		-bigwig_merged=rna_merged.bw
