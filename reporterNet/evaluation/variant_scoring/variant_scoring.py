## adapted from https://github.com/kundajelab/variant-scorer
from reporterNet.evaluation.variant_scoring.utils import *
from reporterNet.utils.argparsers import *
from tensorflow.keras.models import Sequential, Model, load_model
from tqdm import tqdm
import pandas as pd

def variant_score():
    parser = variant_scoring_argparser()
    args = parser.parse_args()

    ### load ytable and model 
    variants_table = load_variant_table(args.list,args.schema)
    variants_table = variants_table.fillna('-')
    # print("debug mode: only using first 1000 variants")
    # variants_table = variants_table.head(1000)

    chrom_sizes = pd.read_csv(args.chrom_sizes, header=None, sep='\t', names=['chrom', 'size'])
    chrom_sizes_dict = chrom_sizes.set_index('chrom')['size'].to_dict()

    variants_table = variants_table.loc[variants_table.apply(lambda x: get_valid_variants(x.chr, x.pos, x.allele1, x.allele2, args.input_len, chrom_sizes_dict), axis=1)]
    variants_table.reset_index(drop=True, inplace=True)

    if args.chroms:
        variants_table = variants_table.loc[variants_table['chr'].isin(args.chroms)]
        variants_table.reset_index(drop=True, inplace=True)
    
    print("final input length:", len(variants_table))

    model=load_model(args.model,compile=False)
    if args.corrected_score:         
        model = Model(inputs=[model.input],
                      outputs=[model.get_layer('main_counts_head').output])
        
    ### generate shuffled table for computing pval
    shuf_variants_table = create_shuffle_table(variants_table,args.random_seed, args.total_shuf, args.num_shuf)
    # print("debug mode: only using first 1000 variants")
    # shuf_variants_table = shuf_variants_table.head(1000)
    print("Shuffled variants table shape:", shuf_variants_table.shape)
    
    variant_ids, allele1_pred_activity, allele2_pred_activity = fetch_variant_predictions(model,\
                                                                                    variants_table,\
                                                                                    args.input_len,\
                                                                                    args.genome,\
                                                                                    args.batch_size,\
                                                                                    shuf=False,\
                                                                                    upstream=args.upstream,\
                                                                                    downstream=args.downstream)

    shuf_variant_ids, shuf_allele1_pred_activity, shuf_allele2_pred_activity = fetch_variant_predictions(model,\
                                                                                                    shuf_variants_table,\
                                                                                                    args.input_len,\
                                                                                                    args.genome,\
                                                                                                    args.batch_size,\
                                                                                                    shuf=True,\
                                                                                                    upstream=args.upstream,\
                                                                                                    downstream=args.downstream)

    logfc = np.squeeze(allele2_pred_activity - allele1_pred_activity)
    variants_table["allele1_pred_activity"] = allele1_pred_activity
    variants_table["allele2_pred_activity"] = allele2_pred_activity
    variants_table["logfc"] = logfc
    variants_table["abs_logfc"] = np.abs(logfc)

    shuf_logfc = np.squeeze(shuf_allele2_pred_activity - shuf_allele1_pred_activity)
    shuf_abs_logfc = np.abs(shuf_logfc)

    variants_table["logfc.pval"] = get_pvals(variants_table["logfc"].tolist(), shuf_logfc, tail="both")
    variants_table["abs_logfc.pval"] = get_pvals(variants_table["abs_logfc"].tolist(), shuf_abs_logfc, tail="right")

    variants_table.to_csv(args.out_prefix+".variant_score.tsv",\
                        sep='\t',index=False)

if __name__ == "__main__":
    variant_score()