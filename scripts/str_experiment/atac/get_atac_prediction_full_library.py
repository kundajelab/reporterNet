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

print("fold number: %s, experiment: %s"%(fold_number, experiment))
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


def get_sequences(mpra_df):
    # folds = str(REF_DIR) + "/splits/fold_%s.json"%fold_number
    # with open(folds, 'r') as f:
    #     fold_data = json.load(f)
    # test_chromosomes = fold_data['test']
    # test_df = mpra_df[mpra_df['chromo'].isin(test_chromosomes)]
    test_df = mpra_df
    sequences = []
    revcomp_sequences = []
    flank_size=(2114-1168)//2
    for _,row in tqdm(test_df.iterrows()):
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
            revcomp_sequences += [reverse_complement(new_sequence)]

    sequences = dna_to_one_hot(sequences)
    revcomp_sequences = dna_to_one_hot(revcomp_sequences)
    return sequences, revcomp_sequences

sequences, revcomp_sequences = get_sequences(mpra_df)
predictions = model.predict(sequences,verbose=True,batch_size=128)
revcomp_predictions = model.predict(revcomp_sequences,verbose=True,batch_size=128)
predictions = predictions[1]
revcomp_predictions = revcomp_predictions[1]
prediction = np.average([predictions,revcomp_predictions])
averaged_prediction = np.average(predictions.reshape(-1,20),axis=-1)
os.makedirs(str(OUTPUT_DIR) + "/str_experiments/chrombpnet_models/prediction/%s/"%(experiment), exist_ok=True)
filename = str(OUTPUT_DIR) + "/str_experiments/chrombpnet_models/prediction/%s/fold_%s_mpra_full_predictions.npy" % (experiment,fold_number)
np.save(filename, averaged_prediction)



