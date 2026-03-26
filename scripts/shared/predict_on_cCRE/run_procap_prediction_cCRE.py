import pyfaidx
import sys
import pandas as pd
import os
from tqdm import tqdm
from deeplift.dinuc_shuffle import dinuc_shuffle
import argparse
from tangermeme.utils import one_hot_encode
import os
import numpy as np
import torch
sys.path.append(os.path.abspath('../../../'))
from reporterNet.utils.one_hot import dna_to_one_hot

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

fold_number = int(sys.argv[1])
split_number = int(sys.argv[2])

cCRE_coords = f"../../../outputs/shared/cCRE_predictions/cCRE_windows_split_{split_number}.bed"
cCRE_coords = pd.read_csv(cCRE_coords, sep="\t", header=None)
genome="../../../references/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta"
genome=pyfaidx.Fasta(genome)

model_path = "../../../data/procap/ENCSR220XSM/ENCSR220XSM.fold%s.torch"%fold_number
model = torch.load(model_path, map_location='cuda', weights_only=False)
model.to('cuda')
model.eval()

batch_size = 16
with torch.no_grad():
    procap_prediction = []
    atac_prediction = []
    for i in tqdm(range(0, len(cCRE_coords), batch_size)):
        atac_coordinates_batch = cCRE_coords[i : i + batch_size]

        batch_shuffled_seqs = []
        for i,row in atac_coordinates_batch.iterrows():
            chrom = row[0]
            start = row[1]
            end = row[2]
            shuffled_seq = generate_embedded_shuffles(chrom, start, end, genome, num_shuffles=20, seq_length=2114)
            batch_shuffled_seqs.extend(shuffled_seq)

        batch_shuffled_seqs = dna_to_one_hot(batch_shuffled_seqs)
        rev_batch_shuffled_seqs = batch_shuffled_seqs[:,::-1,::-1].copy()
        batch_shuffled_seqs = torch.from_numpy(batch_shuffled_seqs).cuda().float()
        rev_batch_shuffled_seqs = torch.from_numpy(rev_batch_shuffled_seqs).cuda().float()
        batch_shuffled_seqs = batch_shuffled_seqs.permute(0, 2, 1)  # Change to (batch_size, 4, seq_length)
        rev_batch_shuffled_seqs = rev_batch_shuffled_seqs.permute(0, 2, 1)  # Change to (batch_size, 4, seq_length)
        _, pred_logcounts = model(batch_shuffled_seqs)
        _, pred_logcounts_rc = model(rev_batch_shuffled_seqs)

        avg_pred_logcounts = np.array([
            pred_logcounts.cpu().numpy(), 
            pred_logcounts_rc.cpu().numpy()
        ]).mean(axis=0)
        procap_prediction.extend(avg_pred_logcounts)

print("procap_prediction shape:", np.array(procap_prediction).shape)
np.save('../../../outputs/shared/cCRE_predictions/procap_prediction/fold%s_split%s.npy'%(fold_number,split_number),procap_prediction)



