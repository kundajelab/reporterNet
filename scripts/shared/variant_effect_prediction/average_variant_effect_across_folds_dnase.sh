summary_script=../../../../variant_scoring/variant-scorer/src/variant_summary_across_folds.py

out_dir=../../../outputs/shared/variant_effect/dnase/
python $summary_script \
    -sd $out_dir \
    -sl fold0_variants.variant_scores.with_pvals.tsv \
        fold1_variants.variant_scores.with_pvals.tsv \
        fold2_variants.variant_scores.with_pvals.tsv \
        fold3_variants.variant_scores.with_pvals.tsv \
        fold4_variants.variant_scores.with_pvals.tsv \
    -o $out_dir/fold_averaged.variant_scores.with_pvals \
    -sc chrombpnet
