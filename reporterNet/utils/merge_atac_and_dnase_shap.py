import os
import argparse
import h5py
import hdf5plugin
import numpy as np 
import deepdish as dd
from tqdm import tqdm

def average_shap(shap_dict_list):
    shap_keys = ['raw', 'shap', 'projected_shap']
    total_shap_list = []
    for k in shap_keys:
        shap_list = []
        for i in range(len(shap_dict_list)):
            shap_dict = shap_dict_list[i]
            shap = shap_dict[k]['seq']
            shap_list.append(shap)
        shap_list = np.stack(shap_list)
        shap_list = np.average(shap_list, axis=0)
        total_shap_list.append(shap_list)
    return total_shap_list

def generate_shap_dict(seqs, scores):
    assert seqs.shape == scores.shape
    d = {
        'raw': {'seq': seqs.astype(np.int8)},
        'shap': {'seq': scores.astype(np.float16)},
        'projected_shap': {'seq': (seqs * scores).astype(np.float16)},
    }
    return d
    
def average_shap_segments(sub_atac_raws, sub_atac_scores, stride, num_segments, segment_length):
    total_length = stride * (num_segments - 1) + segment_length 
    atac_score_sum = np.zeros((4, total_length))
    atac_score_count = np.zeros((4, total_length))
    atac_raw_sum = np.zeros((4, total_length))
    atac_raw_count = np.zeros((4, total_length))
    
    for i in range(num_segments):
        start = i * stride
        end = start + segment_length
        atac_raw_sum[:, start:end] += sub_atac_raws[i]
        atac_raw_count[:, start:end] += 1
        atac_score_sum[:, start:end] += sub_atac_scores[i]
        atac_score_count[:, start:end] += 1
        
    atac_raw_averaged = atac_raw_sum / atac_raw_count
    atac_scores_averaged = atac_score_sum / atac_score_count
    
    # Assertions to ensure one-hot encoding remains intact
    assert ((atac_raw_averaged.sum(0) == 1) | (atac_raw_averaged.sum(0) == 0)).all()
    assert ((atac_raw_averaged == 1) | (atac_raw_averaged == 0)).all()
    
    return atac_raw_averaged, atac_scores_averaged

def process_atac(args):
    print("--- Processing ATAC Scores ---")
    fold_averaged_atac_raw_list = []
    fold_averaged_atac_shap_list = []
    atac_raw_buffer = []
    atac_scores_buffer = []
    
    for split in tqdm(range(args.num_splits), desc="Splits"):
        atac_shap_raw_averaged = []
        atac_shap_scores_averaged = []
        
        for fold in range(args.num_folds):
            filepath = os.path.join(args.atac_dir, f"fold{fold}_split{split}.shap_scores.h5")
            with h5py.File(filepath, 'r') as atac_shap:
                if args.flank_size != None:
                    atac_shap_raw_averaged.append(atac_shap['raw']['seq'][:,:,args.flank_size:-args.flank_size])
                    atac_shap_scores_averaged.append(atac_shap['shap']['seq'][:,:,args.flank_size:-args.flank_size])
                else:
                    atac_shap_raw_averaged.append(atac_shap['raw']['seq'][:])
                    atac_shap_scores_averaged.append(atac_shap['shap']['seq'][:])
                    
        atac_shap_raw_averaged = np.average(np.stack(atac_shap_raw_averaged), axis=0)
        atac_shap_scores_averaged = np.average(np.stack(atac_shap_scores_averaged), axis=0)

        for i in range(atac_shap_raw_averaged.shape[0]):
            atac_raw_buffer.append(atac_shap_raw_averaged[i])
            atac_scores_buffer.append(atac_shap_scores_averaged[i])

            if len(atac_raw_buffer) == args.num_segments:
                sub_raws = np.stack(atac_raw_buffer)
                sub_scores = np.stack(atac_scores_buffer)

                avg_raw, avg_scores = average_shap_segments(
                    sub_raws, sub_scores, args.stride, args.num_segments, args.segment_length
                )
                fold_averaged_atac_raw_list.append(avg_raw)
                fold_averaged_atac_shap_list.append(avg_scores)

                atac_raw_buffer = []
                atac_scores_buffer = [] 
                
    fold_averaged_atac_raw_list = np.stack(fold_averaged_atac_raw_list)
    fold_averaged_atac_shap_list = np.stack(fold_averaged_atac_shap_list)
    
    # Slicing
    start_idx = args.slice_start
    end_idx = args.slice_start + args.slice_length
    sliced_raw = fold_averaged_atac_raw_list[:, :, start_idx:end_idx]
    sliced_shap = fold_averaged_atac_shap_list[:, :, start_idx:end_idx]
    
    atac_peak_shap_score_dict = generate_shap_dict(sliced_raw, sliced_shap)
    output_prefix = os.path.join(args.atac_dir, "seq_contrib.counts.fold_mean.atac_peak_all_region")
    
    print(f"Saving ATAC scores to {output_prefix}.h5")
    dd.io.save(f"{output_prefix}.h5", atac_peak_shap_score_dict, compression='blosc')
    return f"{output_prefix}.h5"


def process_dnase(args):
    print("--- Processing DNase Scores ---")
    fold_averaged_dnase_raw_list = []
    fold_averaged_dnase_shap_list = []
    
    for fold in range(args.num_folds):
        filepath = os.path.join(args.dnase_dir, f"fold{fold}.shap_scores.h5")
        with h5py.File(filepath, 'r') as dnase_shap:
            if args.flank_size != None:
                dnase_raws = dnase_shap['raw']['seq'][:,:,args.flank_size:-args.flank_size]
                dnase_scores = dnase_shap['shap']['seq'][:,:,args.flank_size:-args.flank_size]
            else:
                dnase_raws = dnase_shap['raw']['seq'][:]
                dnase_scores = dnase_shap['shap']['seq'][:]

        dnase_raw_averaged_list = []
        dnase_scores_averaged_list = []
        
        for i in tqdm(range(0, len(dnase_raws), args.num_segments), desc=f"Fold {fold} Segments"):
            sub_dnase_raws = dnase_raws[i:i + args.num_segments]
            sub_dnase_scores = dnase_scores[i:i + args.num_segments]
            
            if len(sub_dnase_raws) != args.num_segments:
                continue # Skip if we don't have a full set of segments
                
            avg_raw, avg_scores = average_shap_segments(
                sub_dnase_raws, sub_dnase_scores, args.stride, args.num_segments, args.segment_length
            )
            dnase_raw_averaged_list.append(avg_raw)
            dnase_scores_averaged_list.append(avg_scores)
            
        fold_averaged_dnase_raw_list.append(np.stack(dnase_raw_averaged_list))
        fold_averaged_dnase_shap_list.append(np.stack(dnase_scores_averaged_list))

    fold_averaged_dnase_raw_list = np.average(np.stack(fold_averaged_dnase_raw_list), axis=0)
    fold_averaged_dnase_shap_list = np.average(np.stack(fold_averaged_dnase_shap_list), axis=0)
    
    # Slicing
    start_idx = args.slice_start
    end_idx = args.slice_start + args.slice_length
    sliced_raw = fold_averaged_dnase_raw_list[:, :, start_idx:end_idx]
    sliced_shap = fold_averaged_dnase_shap_list[:, :, start_idx:end_idx]
    
    dnase_peak_shap_score_dict = generate_shap_dict(sliced_raw, sliced_shap)
    output_prefix = os.path.join(args.dnase_dir, "seq_contrib.counts.fold_mean.dnase_peak")
    
    print(f"Saving DNase scores to {output_prefix}.h5")
    dd.io.save(f"{output_prefix}.h5", dnase_peak_shap_score_dict, compression='blosc')
    return f"{output_prefix}.h5"


def merge_interpretations(args, atac_file, dnase_file):
    print("--- Merging ATAC and DNase Scores ---")
    os.makedirs(args.final_output_dir, exist_ok=True)
    
    with h5py.File(atac_file, 'r') as atac_data:
        atac_all_raws = atac_data['raw']['seq'][:]
        atac_all_shaps = atac_data['shap']['seq'][:]

    peak_idx = np.load(args.peak_index_file)
    atac_peak_raws = atac_all_raws[peak_idx, :, :]
    atac_peak_shaps = atac_all_shaps[peak_idx, :, :]

    with h5py.File(dnase_file, 'r') as dnase_data:
        dnase_peak_raws = dnase_data['raw']['seq'][:]
        dnase_peak_shaps = dnase_data['shap']['seq'][:]

    dnase_atac_peak_raws = np.concatenate([dnase_peak_raws, atac_peak_raws], axis=0)
    dnase_atac_peak_shaps = np.concatenate([dnase_peak_shaps, atac_peak_shaps], axis=0)

    merged_score_dict = generate_shap_dict(dnase_atac_peak_raws, dnase_atac_peak_shaps)
    output_prefix = os.path.join(args.final_output_dir, "seq_contrib.counts.fold_mean.atac_and_dnase_peak")
    
    print(f"Saving Merged scores to {output_prefix}.h5")
    dd.io.save(f"{output_prefix}.h5", merged_score_dict, compression='blosc')


def main():
    parser = argparse.ArgumentParser(description="Process and merge ATAC and DNase SHAP scores.")
    
    # Directory arguments
    parser.add_argument("--atac-dir", required=True, help="Directory containing ATAC SHAP scores")
    parser.add_argument("--dnase-dir", required=True, help="Directory containing DNase SHAP scores")
    parser.add_argument("--final-output-dir", required=True, help="Directory for the final merged output")
    parser.add_argument("--peak-index-file", required=True, help="Path to the ATAC peak index .npy file")
    
    # Processing parameters
    parser.add_argument("--stride", type=int, default=250, help="Stride length for segments")
    parser.add_argument("--num-segments", type=int, default=9, help="Number of segments")
    parser.add_argument("--segment-length", type=int, default=500, help="Length of each segment")
    parser.add_argument("--num-splits", type=int, default=10, help="Number of data splits (ATAC)")
    parser.add_argument("--num-folds", type=int, default=5, help="Number of data folds")
    
    # Slicing parameters
    parser.add_argument("--slice-start", type=int, default=125, help="Start index for slicing")
    parser.add_argument("--slice-length", type=int, default=2114, help="Length of the slice")

    parser.add_argument("--flank-size", type=int, default=None, help="Size of flanking regions to remove from SHAP scores")

    args = parser.parse_args()

    # Run processing
    atac_output_file = process_atac(args)
    dnase_output_file = process_dnase(args)
    merge_interpretations(args, atac_output_file, dnase_output_file)

if __name__ == "__main__":
    main()