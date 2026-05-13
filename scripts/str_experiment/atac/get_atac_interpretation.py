import os
import glob
from reporterNet.utils.paths import DATA_DIR
from reporterNet.utils.paths import REF_DIR
from reporterNet.utils.paths import OUTPUT_DIR
import pandas as pd
from sklearn.metrics import mean_squared_error
import scipy
import keras
import json 
from reporterNet.utils.one_hot import dna_to_one_hot
from tqdm import tqdm
import sys
import pyfaidx
import numpy as np
from reporterNet.evaluation.shap_utils import dinuc_shuffle
from reporterNet.evaluation.interpretation import *
import os

def split_mpra_df(df, split_number=5):
    chunks = np.array_split(df, split_number)
    return chunks


def get_shap_chrombpnet(model,input_seq,num_shuffles,seed):
    predictions = model.predict((input_seq))
    counts_model_input = model.input
    counts_input = input_seq

    model_counts_explainer = shap.explainers.deep.TFDeepExplainer(
        (counts_model_input, model.outputs[1]),
        shuffle_several_times(num_shuffles,seed),
        combine_mult_and_diffref=combine_mult_and_diffref)

    counts_shap_scores = model_counts_explainer.shap_values(
        counts_input, progress_message=100)
    return counts_shap_scores

genome=str(REF_DIR)+"/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta"
genome = pyfaidx.Fasta(genome)
nonpeak_regions = str(OUTPUT_DIR) + "/str_experiments/chrombpnet_models/hek293/pretrained_bias_model/fold0/auxiliary/filtered.nonpeaks.bed"
nonpeak_df = pd.read_csv(nonpeak_regions, sep='\t', header=None)
nonpeak_sample = nonpeak_df.sample(n=20, random_state=42)
background_seqs = []
for index, row in nonpeak_sample.iterrows():
    chromo,start,end = row.values[0], row.values[1], row.values[2]
    assert end - start == 2114
    seq = genome[chromo][start:end].seq
    seq = dinuc_shuffle(seq,num_shufs=1,rng=np.random.RandomState(42))
    background_seqs.append(seq[0])

fold_number = sys.argv[1]
split_number = sys.argv[2]
experiment = sys.argv[3]
print("fold number: %s, split number: %s, experiment: %s"%(fold_number, split_number, experiment))
if experiment == 'deep_perturbation':
    model_path = str(OUTPUT_DIR) + "/str_experiments/chrombpnet_models/hek293/pretrained_bias_model/fold%s/models/chrombpnet_nobias.h5"%fold_number
    model = keras.models.load_model(model_path)
    mpra_df = str(DATA_DIR) + "/str_colab/mpra_deep_perturbation_exp_seq_formatted.tsv"
    mpra_df = pd.read_csv(mpra_df, sep='\t')
elif experiment == "hSTR2":
    model_path = str(OUTPUT_DIR) + "/str_experiments/chrombpnet_models/hek293/pretrained_bias_model/fold%s/models/chrombpnet_nobias.h5"%fold_number
    model = keras.models.load_model(model_path)
    mpra_df = str(DATA_DIR) + "/str_colab/hSTR2_training_matrix_with_coordinates.tsv"
    mpra_df = pd.read_csv(mpra_df, sep='\t')
else:
    assert experiment == "hela"
    model_path = str(OUTPUT_DIR) + "/str_experiments/chrombpnet_models/hela/ENCFF461UPD/fold_%s/model.chrombpnet_nobias.fold_%s.ENCSR959ZXU.h5"
    model_path = model_path % (fold_number, fold_number)
    model = keras.models.load_model(model_path)
    mpra_df = str(DATA_DIR) + "/str_colab/MPRA_training_Hela_with_chromos.tsv"
    mpra_df = pd.read_csv(mpra_df, sep='\t')

mpra_chunks = split_mpra_df(mpra_df, split_number=5)
mpra_df = mpra_chunks[int(split_number)]
sequences = []
flank_size=(2114-1168)//2
for _,row in tqdm(mpra_df.iterrows()):
    sequence = row['sequence']
    for j in range(len(background_seqs)):
        shuffled_s = background_seqs[j]
        up_shuffled = shuffled_s[:flank_size]
        down_shuffled = shuffled_s[-flank_size:]
        new_sequence = up_shuffled  + sequence  + down_shuffled
        if len(new_sequence) < 2114:
            new_sequence = new_sequence + 'N'  *(2114-len(new_sequence))
        assert len(new_sequence) == 2114
        sequences += [new_sequence]
sequences = dna_to_one_hot(sequences)
num_shuffles=20
seed=42
shap_scores = get_shap_chrombpnet(model,sequences,num_shuffles,seed)
shap_scores = np.array(shap_scores)
shap_scores=np.average(shap_scores.reshape(-1,20,2114,4),axis=1)
print(shap_scores.shape)

filename = str(OUTPUT_DIR) + "/str_experiments/chrombpnet_models/interpretations/%s/fold%s_split%s_shap_scores.npy"%(experiment, fold_number, split_number)
os.makedirs(os.path.dirname(filename), exist_ok=True)
np.save(filename, shap_scores)