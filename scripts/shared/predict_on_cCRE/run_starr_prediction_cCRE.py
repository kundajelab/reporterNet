import pyfaidx
import sys
import pandas as pd
from keras.models import load_model,Model
import gc
import tensorflow as tf
import numpy as np
import os
from tqdm import tqdm
import sys
import pyfaidx
from reporterNet.utils.paths import DATA_DIR
from reporterNet.utils.paths import REF_DIR
from reporterNet.utils.paths import OUTPUT_DIR
from reporterNet.utils.one_hot import dna_to_one_hot
from reporterNet.evaluation.shap_utils import dinuc_shuffle

fold_number = int(sys.argv[1])
split_number = int(sys.argv[2])
model_type = sys.argv[3]

# cCRE_coords = f"{OUTPUT_DIR}/shared/cCRE_predictions/cCRE_windows_split_{split_number}.bed"
cCRE_coords = f"{DATA_DIR}/STARR-Silencers.Robust.bed"
cCRE_coords = pd.read_csv(cCRE_coords, sep="\t", header=None)
print(cCRE_coords.head())
genome = str(REF_DIR) + "/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta"
genome=pyfaidx.Fasta(genome)

def generate_embedded_shuffles(chrom, start, end, fasta_obj, num_shuffles=20, seq_length=2114):
    """
    Fetches the cCRE (enforcing a minimum 200bp core size) and necessary flanks 
    to reach `seq_length`. Shuffles the flanks and embeds the core in the center.
    """
    # 1. Enforce the 200bp minimum core size for MPRA consistency
    original_length = end - start
    
    if original_length < 200:
        center = (start + end) // 2
        core_start = center - 100
        core_end = center + 100
    else:
        core_start = start
        core_end = end
        
    core_len = core_end - core_start
    assert core_len <= seq_length, f"Core cCRE ({core_len}bp) exceeds target {seq_length}bp"
    
    pad_total = seq_length - core_len
    pad_left = pad_total // 2
    pad_right = pad_total - pad_left
    
    window_start = core_start - pad_left
    window_end = core_end + pad_right
    
    if window_start < 0:
        shift = abs(window_start)
        window_start = 0
        # We shift the window, but the core_start and core_end remain 
        # locked in their true genomic positions.
        window_end += shift

    left_flank = str(fasta_obj[chrom][window_start : core_start]).upper()
    core_ccre = str(fasta_obj[chrom][core_start : core_end]).upper()
    right_flank = str(fasta_obj[chrom][core_end : window_end]).upper()
    
    if len(left_flank) + len(core_ccre) + len(right_flank) < seq_length:
        raise ValueError(f"Region {chrom}:{start}-{end} is too close to the 3' chromosome edge to extract {seq_length}bp.")
    
    shuffled_lefts = dinuc_shuffle(left_flank, num_shuffles)
    shuffled_rights = dinuc_shuffle(right_flank, num_shuffles)
    
    shuffled_seqs = []
    for i in range(num_shuffles):
        new_seq = shuffled_lefts[i] + core_ccre + shuffled_rights[i]
        
        assert len(new_seq) == seq_length, f"Expected {seq_length}, got {len(new_seq)}"
        shuffled_seqs.append(new_seq)
        
    return shuffled_seqs

if model_type == 'wgs_starr':
    print("Loading wgs_starr model")
    mpra_save_dir = '%s/models/wgs_starr/five_fold_models/'%OUTPUT_DIR
    mpra_model_name = 'model_fold%s'%fold_number
    mpra_model_path = os.path.join(mpra_save_dir, mpra_model_name + '.h5')
    starr_model = load_model(mpra_model_path,compile=False)
if model_type == "atac_starr":
    print("Loading atac_starr model")
    mpra_save_dir = "%s/models/atac_starr/five_fold_models/"%OUTPUT_DIR
    mpra_model_name = 'model_fold%s.h5'%fold_number
    mpra_model_path = os.path.join(mpra_save_dir, mpra_model_name)
    starr_model = load_model(mpra_model_path,compile=False)

batch_size = 128
starr_prediction = []
for i in tqdm(range(0, len(cCRE_coords), batch_size)):
    starr_coordinates_batch = cCRE_coords[i : i + batch_size]

    starr_shuffled_seqs = []
    for i,row in starr_coordinates_batch.iterrows():
        chrom = row[0]
        start = row[1]
        end = row[2]
        shuffled_seq = generate_embedded_shuffles(chrom, start, end, genome, num_shuffles=20, seq_length=500)
        starr_shuffled_seqs.extend(shuffled_seq)
    starr_shuffled_seqs = dna_to_one_hot(starr_shuffled_seqs)
    rev_starr_shuffled_seqs = starr_shuffled_seqs[:,::-1,::-1]
    starr_shuffled_seqs = np.concatenate([starr_shuffled_seqs, rev_starr_shuffled_seqs], axis=0)
    prediction = starr_model.predict(starr_shuffled_seqs)
    prediction_len = prediction.shape[0]
    fw_prediction = prediction[:prediction_len//2]
    rc_prediction = prediction[prediction_len//2:]
    prediction = np.average([fw_prediction, rc_prediction], axis=0).squeeze()
    starr_prediction.extend(prediction)

starr_prediction = np.array(starr_prediction)
print(starr_prediction.shape)
if model_type == 'wgs_starr':
    # np.save('%s/shared/cCRE_predictions/wgs_starr_prediction/fold%s_split%s.npy'%(OUTPUT_DIR,fold_number,split_number),starr_prediction)
    np.save('%s/shared/cCRE_predictions/wgs_starr_prediction/fold%s_silencers.npy'%(OUTPUT_DIR,fold_number),starr_prediction)
else:
    assert model_type == 'atac_starr'
    np.save('%s/shared/cCRE_predictions/atac_starr_prediction/fold%s_silencers.npy'%(OUTPUT_DIR,fold_number),starr_prediction)
    # np.save('%s/shared/cCRE_predictions/atac_starr_prediction/fold%s_split%s.npy'%(OUTPUT_DIR,fold_number,split_number),starr_prediction)