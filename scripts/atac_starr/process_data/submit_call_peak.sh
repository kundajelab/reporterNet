#!/bin/bash
DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")

fragment_min=100
fragment_max=500
DNA_DIR=$DATA_DIR/atac_starr/dna/fragment_${fragment_min}_${fragment_max}/
RNA_DIR=$DATA_DIR/atac_starr/rna/fragment_${fragment_min}_${fragment_max}/

# sbatch ./call_peak.sh -dna_dir=$DNA_DIR \
# 				-peak_output_dir=$RNA_DIR/merged_rna_peaks/ \
# 				-dna_bam=ENCFF196TXI.fixed.name_sorted.bam,ENCFF316OHL.fixed.name_sorted.bam,ENCFF478GKG.fixed.name_sorted.bam,ENCFF725SGW.fixed.name_sorted.bam,ENCFF841YXB.fixed.name_sorted.bam,ENCFF854NAY.fixed.name_sorted.bam \
# 				-rna_dir=$RNA_DIR \
# 				-rna_bam=ENCFF075YJU.fixed.name_sorted.bam,ENCFF160UNS.fixed.name_sorted.bam,ENCFF385LFG.fixed.name_sorted.bam,ENCFF945GYB.fixed.name_sorted.bam \
# 				-peak_file_prefix=merged_rna_peaks \
# 				-peak_calling_type=rna

# sbatch ./call_peak.sh -dna_dir=$DNA_DIR \
# 			-peak_output_dir=$DNA_DIR/merged_dna_peaks/ \
# 			-dna_bam=ENCFF196TXI.fixed.name_sorted.bam,ENCFF316OHL.fixed.name_sorted.bam,ENCFF478GKG.fixed.name_sorted.bam,ENCFF725SGW.fixed.name_sorted.bam,ENCFF841YXB.fixed.name_sorted.bam,ENCFF854NAY.fixed.name_sorted.bam \
# 			-peak_file_prefix=merged_dna_peaks \
# 			-peak_calling_type=dna


# sbatch ./call_peak_pval_1e-4.sh -dna_dir=$DNA_DIR \
# 				-peak_output_dir=$RNA_DIR/merged_rna_peaks_pval-4/ \
# 				-dna_bam=ENCFF196TXI.fixed.name_sorted.bam,ENCFF316OHL.fixed.name_sorted.bam,ENCFF478GKG.fixed.name_sorted.bam,ENCFF725SGW.fixed.name_sorted.bam,ENCFF841YXB.fixed.name_sorted.bam,ENCFF854NAY.fixed.name_sorted.bam \
# 				-rna_dir=$RNA_DIR \
# 				-rna_bam=ENCFF075YJU.fixed.name_sorted.bam,ENCFF160UNS.fixed.name_sorted.bam,ENCFF385LFG.fixed.name_sorted.bam,ENCFF945GYB.fixed.name_sorted.bam \
# 				-peak_file_prefix=merged_rna_peaks \
# 				-peak_calling_type=rna

sbatch ./call_peak_pval_1e-3.sh -dna_dir=$DNA_DIR \
				-peak_output_dir=$RNA_DIR/merged_rna_peaks_pval-3/ \
				-dna_bam=ENCFF196TXI.fixed.name_sorted.bam,ENCFF316OHL.fixed.name_sorted.bam,ENCFF478GKG.fixed.name_sorted.bam,ENCFF725SGW.fixed.name_sorted.bam,ENCFF841YXB.fixed.name_sorted.bam,ENCFF854NAY.fixed.name_sorted.bam \
				-rna_dir=$RNA_DIR \
				-rna_bam=ENCFF075YJU.fixed.name_sorted.bam,ENCFF160UNS.fixed.name_sorted.bam,ENCFF385LFG.fixed.name_sorted.bam,ENCFF945GYB.fixed.name_sorted.bam \
				-peak_file_prefix=merged_rna_peaks \
				-peak_calling_type=rna
