#!/bin/bash
DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")
RNA_DIR=$DATA_DIR/wgs_starr/rna/
DNA_DIR=$DATA_DIR/wgs_starr/dna/


sbatch ./call_peak.sh -dna_dir=$DNA_DIR \
				-peak_output_dir=$RNA_DIR/merged_rna_peaks/ \
				-dna_bam=ENCFF778LRW.name_sorted.bam \
				-rna_dir=$RNA_DIR \
				-rna_bam=ENCFF058NAC.name_sorted.bam,ENCFF294XNE.name_sorted.bam,ENCFF692WJN.name_sorted.bam \
				-peak_file_prefix=merged_rna_peaks \
				-peak_calling_type=rna

