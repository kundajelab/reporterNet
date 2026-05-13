import pyfaidx
import sys
import pandas as pd
from keras.models import load_model
import gc
import tensorflow as tf
import numpy as np
import os
from tqdm import tqdm
import sys

from reporterNet.utils.paths import DATA_DIR
from reporterNet.utils.paths import REF_DIR
from reporterNet.utils.paths import OUTPUT_DIR
from reporterNet.utils.one_hot import dna_to_one_hot

fold_number = int(sys.argv[1])
genome=str(REF_DIR) + "/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta"
genome=pyfaidx.Fasta(genome)
mpra_coordinates = pd.read_csv(str(OUTPUT_DIR)+'/shared/cCRE_predictions/mpra_silencer_windows.bed',sep='\t',header=None)
print(mpra_coordinates.head())

UPSTREAM = 'ACGAAAATGTTGGATGCTCATACTCGTCCTTTTTCAATATTATTGAAGCATTTATCAGGGTTACTAGTACGTCTCTCAAGGATAAGTAAGTAATATTAAGGTACGGGAGGTATTGGACAGGCCGCAATAAAATATCTTTATTTTCATTACATCTGTGTGTTGGTTTTTTGTGTGAATCGATAGTACTAACATACGCTCTCCATCAAAACAAAACGAAACAAAACAAACTAGCAAAATAGGCTGTCCCCAGTGCAAGTGCAGGTGCCAGAACATTTCTCTGGCCTAACTGGCCGCTTGACG'
DOWNSTREAM = 'CACTGCGGCTCCTGCGATCTAACTGGCCGGTACCTGAGCTCGCTAGCCTCGAGGATATCAAGATCTGGCCTCGGCGGCCAAGCTTAGACACTAGAGGGTATATAATGGAAGCTCGACTTCCAGCTTGGCAATCCGGTACTGTTGGTAAAGCCACCATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCT'
UPSTREAM=UPSTREAM[100:]
DOWNSTREAM=DOWNSTREAM[:-100]
def get_mpra_seq(chromo,start,end):
    seq = genome[chromo][start:end].seq
    seq = UPSTREAM + seq + DOWNSTREAM
    assert len(seq) == 600
    return seq

mpra_seqs = []
for i,row in mpra_coordinates.iterrows():
    chromo = row[0]
    start = row[1]
    end = row[2]
    mpra_seqs += [get_mpra_seq(chromo,start,end)]
mpra_seqs = dna_to_one_hot(mpra_seqs)
rev_mpra_seqs = mpra_seqs[:,::-1,::-1]
mpra_seqs = np.concatenate([mpra_seqs, rev_mpra_seqs], axis=0)
print(mpra_seqs.shape)
mpra_save_dir = '%s/models/mpra/five_fold_models'%OUTPUT_DIR
mpra_model_name = 'mpra_fold%s_model'%fold_number
mpra_model_path = os.path.join(mpra_save_dir, mpra_model_name + '.h5')
mpra_model = load_model(mpra_model_path,compile=False)
mpra_prediction = mpra_model.predict(mpra_seqs,verbose=1,batch_size=256)
# np.save(str(OUTPUT_DIR) + '/shared/cCRE_predictions/mpra_prediction/fold%s.npy'%fold_number,mpra_prediction)
np.save(str(OUTPUT_DIR) + '/shared/cCRE_predictions/mpra_prediction/fold%s_silencer.npy'%fold_number,mpra_prediction)

