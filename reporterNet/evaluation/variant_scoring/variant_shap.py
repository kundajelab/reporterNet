## adapted from https://github.com/kundajelab/variant-scorer
from reporterNet.evaluation.variant_scoring.utils import *
from reporterNet.utils.argparsers import *
from tensorflow.keras.models import Sequential, Model, load_model
from tqdm import tqdm
import pandas as pd
import tensorflow 
import deepdish as dd
tensorflow.compat.v1.disable_v2_behavior()

def variant_shap():
    parser = variant_scoring_argparser()
    args = parser.parse_args()

    ### load ytable and model 
    variants_table = load_variant_table(args.list,args.schema)
    variants_table = variants_table.fillna('-')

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
        
    _ = get_variant_shap(model, variants_table,args.out_prefix,\
                        args.input_len, args.genome,\
                        args.batch_size, args.num_shuffles, args.seed, \
                        shuf=False, upstream=args.upstream, downstream=args.downstream)
    
    

if __name__ == "__main__":
    variant_shap()