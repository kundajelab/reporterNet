import argparse
from tangermeme.utils import one_hot_encode
import pandas as pd
import os
import torch
import numpy as np
import deepdish as dd
import pandas as pd
import pyfaidx
def parse_args():
    parser = argparse.ArgumentParser(description="Process input parameters for model evaluation or training.")
    
    parser.add_argument('--split_number', type=int, required=True,
                        help='The data split number (integer).')
    
    parser.add_argument('--fold_number', type=int, required=True,
                        help='The fold number for cross-validation (integer).')
    
    return parser.parse_args()


# This is function takes in a one-hot encoded DNA sequence and
# outputs a ProCapNet prediction. For best results, this function
# averages preds across forward vs. reverse-complemented sequences.

# def predict_one_fold(sequences, model_path, cpu=False):
#     sequences_rc = torch.flip(sequences, [1,2])

#     device = torch.device("cpu" if cpu else "cuda")
#     model = torch.load(model_path, map_location=device, weights_only=False)
#     model.to(device)
#     model.eval()

#     # On CPU:
#     if cpu:
#         pred_profiles, pred_logcounts = model.predict(sequences)
#         pred_profiles_rc, pred_logcounts_rc = model.predict(sequences_rc)

#     # On GPU:
#     else:
#         model = model.cuda()
#         pred_profiles, pred_logcounts = model.predict(sequences.cuda())
#         pred_profiles_rc, pred_logcounts_rc = model.predict(sequences_rc.cuda())

#     avg_pred_profiles = np.log(np.array([np.exp(pred_profiles), np.exp(pred_profiles_rc)]).mean(axis=0))
#     avg_pred_logcounts = np.array([pred_logcounts, pred_logcounts_rc]).mean(axis=0)

#     return avg_pred_profiles, avg_pred_logcounts


# For best results, this function averages the prediction across
# model folds and forward vs. reverse-complemented sequences.

# def procapnet_predict(sequences_to_predict, cpu=False):
#     # input should be a PyTorch Tensor of shape
#     # (num_sequences, num_bases=4, sequence_length=2114)
#     assert len(sequences_to_predict.shape) == 3, sequences_to_predict.shape
#     assert sequences_to_predict.shape[1] == 4, sequences_to_predict.shape

#     pred_profiles_across_folds = []
#     pred_logcounts_across_folds = []

#     for fold_num in range(7):
#         _pred_profiles, _pred_logcounts = predict_one_fold(sequences_to_predict,
#                                                            fold_num, cpu=cpu)
#         pred_profiles_across_folds.append(_pred_profiles)
#         pred_logcounts_across_folds.append(_pred_logcounts)

#     # take the average across all model folds
#     # (in softmax-probs space for profiles, log space for counts)
#     avg_pred_profiles = np.mean(np.exp(pred_profiles_across_folds), axis=0)
#     avg_pred_logcounts = np.mean(pred_logcounts_across_folds, axis=0)

#     # then, profile and counts tasks can be combined into a final prediction
#     # (preds are now on a scale comparable to observed PRO-cap data)
#     predictions = avg_pred_profiles * np.exp(avg_pred_logcounts)

#     return predictions

import numpy as np
import torch
from captum.attr import DeepLiftShap
from tqdm import tqdm

from tangermeme.ersatz import dinucleotide_shuffle


class ProfileModelWrapper(torch.nn.Module):
    # this wrapper assumes:
    # 1) the model's profile head outputs pre-softmax logits
    # 2) the profile output has the last axis as the profile-length dimension
    # 3) the softmax should be applied over both strands at the same time
    #      (a ala Jacob's bpnetlite implementation of BPNet)
    # 4) the profile head is the first of two model outputs

    def __init__(self, model):
        super(ProfileModelWrapper, self).__init__()
        self.model = model

    def forward(self, X):
        logits, _ = self.model(X)
        logits = logits.reshape(logits.shape[0], -1)
        mean_norm_logits = logits - torch.mean(logits, axis = -1, keepdims = True)
        softmax_probs = torch.nn.Softmax(dim=-1)(mean_norm_logits.detach())
        return (mean_norm_logits * softmax_probs).sum(axis=-1)


class CountsModelWrapper(torch.nn.Module):
    # this wrapper assumes the counts head is the second of two model outputs

    def __init__(self, model):
        super(CountsModelWrapper, self).__init__()
        self.model = model

    def forward(self, X):
        _, logcounts = self.model(X)
        return logcounts



def run_deepshap_one_fold(sequences, model_path, num_shufs = 20):
    assert len(sequences.shape) == 3 and sequences.shape[1] == 4, sequences.shape

    model = torch.load(model_path, map_location='cuda', weights_only=False)
    model.to('cuda')
    model.eval()

    prof_attrs = []
    count_attrs = []

    # create a reference of dinucleotide shuffled sequences
    # (deepshap will contrast the input sequences with these references)

    ref_seqs_all = dinucleotide_shuffle(sequences)
    # ref_seqs_all_rc = torch.flip(ref_seqs_all, [1,2])

    with torch.no_grad():
        prof_explainer = DeepLiftShap(ProfileModelWrapper(model))
        count_explainer = DeepLiftShap(CountsModelWrapper(model))

        for i in tqdm(range(len(sequences))):
            # use a batch of 1 so that reference is generated for each seq
            seq = sequences[i : i + 1].float()
            # seq_rc = torch.flip(seq, [1,2])

            ref_seqs = ref_seqs_all[i]
            # ref_seqs_rc = ref_seqs_all_rc[i]

            # calculate attributions according to profile task (avg fwd and rev strands)

            prof_attrs_fwd = prof_explainer.attribute(seq.cuda(), ref_seqs.cuda()).cpu().numpy()
            # prof_attrs_rc = prof_explainer.attribute(seq_rc.cuda(), ref_seqs_rc.cuda()).cpu().numpy()[:, ::-1, ::-1]

            prof_attrs.append(np.array(prof_attrs_fwd))

            # calculate attributions according to counts task (avg fwd and rev strands)

            count_attrs_fwd = count_explainer.attribute(seq.cuda(), ref_seqs.cuda()).cpu().numpy()
            # count_attrs_rc = count_explainer.attribute(seq_rc.cuda(), ref_seqs_rc.cuda()).cpu().numpy()[:, ::-1, ::-1]

            count_attrs.append(np.array(count_attrs_fwd))

    prof_attrs = np.concatenate(prof_attrs)
    count_attrs = np.concatenate(count_attrs)
    return prof_attrs, count_attrs

if __name__ == "__main__":
    args = parse_args()
    print(f"Split Number: {args.split_number}")
    print(f"Fold Number: {args.fold_number}")
    split_number = args.split_number
    fold_number = args.fold_number
    output_dir="../../data/procap/interpretation/atac_peak_interpretation/"
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
    output_prefix = "../../data/procap/interpretation/atac_peak_interpretation/fold%s_split%s"%(fold_number,split_number)
    genome=pyfaidx.Fasta("../../references/hg38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta")
    atac_peak="../../data/atac/k562/atac_interpretation_regions/atac_interpretation_regions_split%s.tsv"%split_number
    atac_peak = pd.read_csv(atac_peak,sep='\t',header=None)
    total_seqs = []
    for i,row in atac_peak.iterrows():
        chromo,start,end = row.values[:3]
        summit = row.values[-1]
        assert summit == 1057
        assert end - start == 2114
        seq = genome[chromo][start:end].seq.upper()
        total_seqs += [one_hot_encode(seq).to(dtype=torch.float32)]
    total_seqs = torch.stack(total_seqs)
    prof_attrs = []
    count_attrs = []
    model_path = "../../data/procap/ENCSR220XSM/ENCSR220XSM.fold%s.torch"%fold_number
    _prof_attrs, _count_attrs = run_deepshap_one_fold(total_seqs, model_path, num_shufs = 20)
    prof_attrs.append(_prof_attrs)
    count_attrs.append(_count_attrs)

    prof_attrs=np.concatenate(prof_attrs)
    count_attrs=np.concatenate(count_attrs)
    
    total_seqs = total_seqs.numpy()
    np.save(f"{output_prefix}.total_seqs.npy", total_seqs)
    np.save(f"{output_prefix}.prof_scores.npy", prof_attrs)
    np.save(f"{output_prefix}.count_scores.npy", count_attrs)