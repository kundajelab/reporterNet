from keras.models import Sequential, Model, load_model
import pyfaidx
import numpy as np
import deepdish as dd
import pandas as pd
import shap
from reporterNet.evaluation.shap_utils import * 
from reporterNet.utils.argparsers import *
from reporterNet.utils.one_hot import *
from reporterNet.utils.load_data import *
import tensorflow
tensorflow.compat.v1.disable_v2_behavior()
import tensorflow as tf
import keras

def get_shap(model,input_seq,num_shuffles,seed):
    predictions = model.predict((input_seq))
    counts_model_input = model.input
    counts_input = input_seq

    model_counts_explainer = shap.explainers.deep.TFDeepExplainer(
        (counts_model_input, model.outputs[0]),
        shuffle_several_times(num_shuffles,seed),
        combine_mult_and_diffref=combine_mult_and_diffref)

    counts_shap_scores = model_counts_explainer.shap_values(
        counts_input, progress_message=100)
    return counts_shap_scores

def generate_shap_dict(seqs, scores):
    assert(seqs.shape==scores.shape)
    assert(seqs.shape[2]==4)

    # construct a dictionary for the raw shap scores and the
    # the projected shap scores
    # MODISCO workflow expects one hot sequences with shape (None,4,inputlen)
    d = {
            'raw': {'seq': np.transpose(seqs, (0, 2, 1)).astype(np.int8)},
            'shap': {'seq': np.transpose(scores, (0, 2, 1)).astype(np.float16)},
            'projected_shap': {'seq': np.transpose(seqs*scores, (0, 2, 1)).astype(np.float16)}
        }

    return d

def interpretation():
    parser = interpretation_argparser()
    args = parser.parse_args()
    model_path = args.model
    input_seq_len = args.input_seq_len
    model = keras.models.load_model(model_path,compile=False)
    genome = pyfaidx.Fasta(args.reference_genome)
    upstream = args.upstream
    downstream = args.downstream
    num_shuffles = args.num_shuffles
    seed = args.seed
    output_prefix=args.output_prefix
    
    if args.input_format == 'peak':
        if args.upstream is not None:
            adjusted_input_seq_len = (input_seq_len-len(upstream)-len(downstream))
        else:
            adjusted_input_seq_len = input_seq_len
        region_df = pd.read_csv(args.bed_file, sep="\t",header=None)
        new_region_df = []
        for i, row in region_df.iterrows():
            chromo, start, end = row.values[:3]
            summit = row.values[-1]
            summit = start + summit
            new_region_df.append([chromo, summit-adjusted_input_seq_len//2, summit+adjusted_input_seq_len//2])

        new_region_df = pd.DataFrame(new_region_df, columns=["chromo","start","end"])
        region_df = new_region_df
        print(region_df.head())
        print("number of seq ", len(region_df))
        sequences = load_sequences_from_df(genome,region_df, input_seq_len, upstream, downstream)

    elif args.input_format == 'mpra_df':
        mpra_df = pd.read_csv(args.bed_file, sep="\t")
        if args.interpretation_threshold:
            assert args.activity_column is not None
            mpra_df = mpra_df[mpra_df[args.activity_column] >= args.interpretation_threshold]
        print(mpra_df.head())
        print("number of seq ", len(mpra_df))
        sequences = load_sequences_from_mpra_df(mpra_df, args.sequence_column, input_seq_len, upstream, downstream)
    else:
        assert args.input_format == 'bed'
        region_df = pd.read_csv(args.bed_file, sep="\t",names=["chromo","start","end"])
        print(region_df.head())
        print("number of seq ", len(region_df))
        sequences = load_sequences_from_df(genome,region_df, input_seq_len, upstream, downstream)

    if args.corrected_score:    
        print("using corrected score")     
        model = Model(inputs=[model.input],
                        outputs=[model.get_layer('main_counts_head').output])
    counts_shap_scores = get_shap(model, sequences, num_shuffles, seed)
    counts_shap_scores = np.squeeze(counts_shap_scores)
    shap_dict = generate_shap_dict(sequences, counts_shap_scores)
    dd.io.save("%s.shap_scores.h5"%output_prefix,
                shap_dict,
                compression='blosc')

if __name__ == '__main__':
    interpretation()






