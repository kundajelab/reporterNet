DATA_DIR=$(python -c "from reporterNet.utils.paths import DATA_DIR; print(DATA_DIR)")
OUTPUT_DIR=$(python -c "from reporterNet.utils.paths import OUTPUT_DIR; print(OUTPUT_DIR)")
REF_DIR=$(python -c "from reporterNet.utils.paths import REF_DIR; print(REF_DIR)")

mpra_df=$DATA_DIR/mpra/mpra_df_with_hg38_coords.tsv
lenti_df=$DATA_DIR/lentimpra/k562_data_with_hg38_coords.tsv
bedtools intersect -wb -wa -a $mpra_df -b $lenti_df -f 0.8 > $OUTPUT_DIR/shared/compare_measurement/mpra_lenti_mpra_intersect.tsv
