import os
import glob
from reporterNet.utils.paths import DATA_DIR
from reporterNet.utils.paths import REF_DIR
from reporterNet.utils.paths import OUTPUT_DIR
import pandas as pd
from sklearn.metrics import mean_squared_error
import scipy
import os
import keras
import json 
from reporterNet.utils.one_hot import dna_to_one_hot
from tqdm import tqdm
import pyfaidx
import numpy as np
from reporterNet.evaluation.shap_utils import dinuc_shuffle
import sys
def parse_metrics(filepath):
    metrics_data = {}
    
    with open(filepath, 'r') as file:
        for line in file:
            line = line.strip()
            if line:
                key, value = line.split(': ')
                metrics_data[key] = float(value)
                
    return metrics_data

def reverse_complement(seq: str) -> str:
    complement = {
        'A': 'T', 'T': 'A',
        'C': 'G', 'G': 'C',
        'N': 'N'}

    seq = seq.upper()
    rev_comp = ''.join(complement.get(base, 'N') for base in reversed(seq))
    return rev_comp


fold_number = sys.argv[1]
experiment = sys.argv[2]


print("fold number: %s, experiment: %s"%(fold_number, experiment))
if experiment == 'deep_perturbation':
    model_dir = str(OUTPUT_DIR) + "/str_experiments/transfer_learning/mpra_deep_perturbation_exp_with_upsample/"
    mpra_df = str(DATA_DIR) + "/str_colab/mpra_deep_perturbation_exp_seq_formatted.tsv"
    mpra_df = pd.read_csv(mpra_df, sep='\t')
elif experiment == "hSTR2":
    model_dir = str(OUTPUT_DIR) + "/str_experiments/transfer_learning/mpra_hstr2_exp_with_upsample/"
    mpra_df = str(DATA_DIR) + "/str_colab/hSTR2_training_matrix_with_coordinates.tsv"
    mpra_df = pd.read_csv(mpra_df, sep='\t')
else:
    assert experiment == "hela"
    model_dir = str(OUTPUT_DIR) + "/str_experiments/transfer_learning/hela_model_with_upsample/"
    mpra_df = str(DATA_DIR) + "/str_colab/MPRA_training_Hela_with_chromos.tsv"
    mpra_df = pd.read_csv(mpra_df, sep='\t')

model_path = "%s/mpra_fold%s_model.h5"%(model_dir, fold_number)
model = keras.models.load_model(model_path,compile=False)

def get_sequences(mpra_df):
    # folds = str(REF_DIR) + "/splits/fold_%s.json"%fold_number
    # with open(folds, 'r') as f:
    #     fold_data = json.load(f)
    # test_chromosomes = fold_data['test']
    # test_df = mpra_df[mpra_df['chromo'].isin(test_chromosomes)]
    test_df = mpra_df
    sequences = []
    revcomp_sequences = []
    for _,row in tqdm(test_df.iterrows()):
        new_sequence = row['sequence']
        if len(new_sequence) < 1168:
            new_sequence = new_sequence + 'N'  *(1168-len(new_sequence))
        assert len(new_sequence) == 1168
        sequences += [new_sequence]
        revcomp_sequences += [reverse_complement(new_sequence)]

    sequences = dna_to_one_hot(sequences)
    revcomp_sequences = dna_to_one_hot(revcomp_sequences)
    return sequences, revcomp_sequences

sequences, revcomp_sequences = get_sequences(mpra_df)
predictions = model.predict(sequences,verbose=True,batch_size=128)
revcomp_predictions = model.predict(revcomp_sequences,verbose=True,batch_size=128)
prediction = np.average([predictions,revcomp_predictions],axis=0)
print(prediction.shape)
filename = model_dir + "mpra_fold%s_full_predictions.npy"%(fold_number)
np.save(filename, prediction)



