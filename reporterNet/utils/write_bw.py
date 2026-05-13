import pandas as pd
import h5py
import hdf5plugin 
import numpy as np
from tqdm import tqdm
from reporterNet.utils.bigwig_helper import read_chrom_sizes, write_bigwig
import argparse

def process_scores_to_bw(peak_file, h5_file, chrom_sizes_path, output_bw, window_len=2114,file_format='Peak'):
    """
    Generalized script to map scores from an HDF5 file onto genomic coordinates
    using the reporterNet bigwig_helper utility.
    """
    
    print(f"Reading chromosome sizes from: {chrom_sizes_path}")
    gs = read_chrom_sizes(chrom_sizes_path)
    gs_dict = {s[0]: s[1] for s in gs}

    print(f"Loading peaks: {peak_file}")
    peak_df = pd.read_csv(peak_file, sep="\t", header=None)
    peak_df.columns = ['chrom', 'start', 'end'] + list(peak_df.columns[3:])
    
    # Calculate window coordinates based on file format
    if file_format.lower() == 'peak':
        # narrowPeak assumes the last column contains the summit offset relative to 'start'
        summit_col = peak_df.columns[-1] 
        peak_df['summit_abs'] = peak_df['start'] + peak_df[summit_col]
        peak_df['new_start'] = peak_df['summit_abs'] - window_len // 2
        peak_df['new_end'] = peak_df['summit_abs'] + window_len // 2
    elif file_format.lower() == 'bed':
        # Standard BED uses the exact start and end coordinates provided
        peak_df['new_start'] = peak_df['start']
        peak_df['new_end'] = peak_df['end']
    else:
        raise ValueError(f"Unsupported format: {file_format}")

    peak_df['orig_index'] = peak_df.index
    final_region_df = []
    final_shap_scores = []
    with h5py.File(h5_file, 'r') as f:
        dset = f['projected_shap']['seq']
        
        assert len(peak_df) == dset.shape[0], "BED file and HDF5 row count mismatch!"
        
        unique_chroms = peak_df['chrom'].unique()
        
        for chrom in tqdm(unique_chroms, desc="Processing Chromosomes"):
            if chrom not in gs_dict:
                continue
                
            chrom_peaks = peak_df[peak_df['chrom'] == chrom]
            chrom_size = gs_dict[chrom]
            
            max_coord = chrom_peaks['new_end'].max()
            arr_len = max(chrom_size, max_coord) + 1
            
            chrom_accum = np.zeros(arr_len, dtype=np.float32)
            chrom_counts = np.zeros(arr_len, dtype=np.uint16)
            
            indices = sorted(chrom_peaks['orig_index'].values)
            batch_data = dset[indices] 
            
            # If data is (N, L, 4), sum across the DNA base dimension
            if len(batch_data.shape) == 3:
                if batch_data.shape[-1] == 4:
                    batch_data = batch_data.sum(axis=-1)
                elif batch_data.shape[-2] == 4:
                    batch_data = batch_data.sum(axis=-2)
            
            # Sort peaks by original index to match the batch_data order
            chrom_peaks_sorted = chrom_peaks.sort_values('orig_index')
            starts = chrom_peaks_sorted['new_start'].values.astype(int)
            ends = chrom_peaks_sorted['new_end'].values.astype(int)
            
            for i in range(len(starts)):
                st, en = starts[i], ends[i]
                if st < 0: st = 0
                
                chrom_accum[st:en] += batch_data[i]
                chrom_counts[st:en] += 1

            mask = chrom_counts > 0
            chrom_accum[mask] /= chrom_counts[mask]
            
            for i in range(len(starts)):
                st, en = starts[i], ends[i]
                mid = (st + en) // 2
                
                region_profile = chrom_accum[st:en]
                
                final_shap_scores.append(region_profile)
                final_region_df.append([chrom, st, en, mid])

    final_shap_scores = np.array(final_shap_scores)
    print(f"Writing BigWig to {output_bw}...")

    # Zip together so scores and regions stay perfectly aligned
    combined = list(zip(final_region_df, final_shap_scores))
    combined.sort(key=lambda x: (x[0][0], x[0][1], x[0][2]))
    
    final_region_df = []
    final_shap_scores = []
    seen = set()
    
    # Filter out exact duplicate regions while rebuilding the lists
    for region, score in combined:
        region_tuple = tuple(region[:3]) 
        if region_tuple not in seen:
            seen.add(region_tuple)
            final_region_df.append(region)
            final_shap_scores.append(score)
    
    write_bigwig(final_shap_scores, final_region_df, gs, output_bw)
    print("Done.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Convert HDF5 SHAP scores to BigWig using peak coordinates.")
    
    parser.add_argument("-p", "--peaks", required=True, help="Path to input peak BED file (narrowPeak recommended)")
    parser.add_argument("-s", "--scores", required=True, help="Path to input HDF5 scores file")
    parser.add_argument("-g", "--genome", required=True, help="Path to chromosome sizes TSV")
    parser.add_argument("-o", "--output", required=True, help="Path for the output BigWig file")
    parser.add_argument("-w", "--window", type=int, default=2114, help="Window length used by the model (default: 2114)")
    parser.add_argument("--format", choices=['Peak', 'BED'], default='Peak', help="Format of the input file (default: Peak)")

    args = parser.parse_args()

    process_scores_to_bw(
        peak_file=args.peaks,
        h5_file=args.scores,
        chrom_sizes_path=args.genome,
        output_bw=args.output,
        window_len=args.window,
        file_format=args.format
    )