import pyBigWig
import os
import pandas as pd
import argparse
import numpy as np
from tqdm import tqdm
import math

def parse_args():
    parser=argparse.ArgumentParser()
    parser.add_argument("-gc","--genomewide_gc", required=True, help="genome wide GC bin")
    parser.add_argument("-cs","--chrom_sizes", required=True, help="chromosome size file")
    parser.add_argument("-o","--output_prefix", required=True, help="output BED file prefix to store the gc content of binned genome. suffix .bed will be appended by the code. If the prefix contains a directory path make sure it exists.")
    parser.add_argument("-f","--inputlen", type=int,default=2114, help="inputlen to use to find gc content")
    parser.add_argument("-s","--stride", type=int,default=1000, help="stride to use for shifting the bins")
    parser.add_argument("-c","--count_threshold", type=int,default=1000, help="count threshold to filter the gc bins")
    parser.add_argument("-bw","--dna_bw", required=True, help="DNA bigwig file")
    parser.add_argument("-bs", "--bw_output_size", type=int,default=1000, help="output window size of the bigwig file")
    return parser.parse_args()

args = parse_args()
input_len = args.inputlen
stride = args.stride
count_threshold = args.count_threshold
dna_bw = args.dna_bw
dna_bw=pyBigWig.open(dna_bw)
gc_bin = args.genomewide_gc
output_prefix = args.output_prefix
bw_output_size = args.bw_output_size

chrom_sizes=pd.read_csv(args.chrom_sizes,sep='\t',header=None)
gc_bin=pd.read_csv(gc_bin,sep='\t',header=None)
chrom_sizes=chrom_sizes[chrom_sizes[0].isin(set(gc_bin[0]))]

assert bw_output_size >= stride and bw_output_size%stride==0
conv_filter = np.zeros(input_len//stride,dtype=int)
center_region_len=bw_output_size//stride
assert (conv_filter.shape[0]-center_region_len)%2 == 0 #need symmetrics
filter_center=conv_filter.shape[0]/2
conv_filter[math.floor(filter_center-center_region_len//2):math.ceil(filter_center+center_region_len//2)]=1

total_dna_count_summed = []
for i,row in tqdm(chrom_sizes.iterrows()):
    chromo, chromo_len = row
    num_bins = int((chromo_len-1)/stride)
    end = num_bins * stride
        
    try:
        dna_count = dna_bw.stats(chromo,0,end, type="sum", nBins=num_bins)
        dna_count_array = np.array(dna_count, dtype=float)
        dna_count_array = np.nan_to_num(dna_count_array)
        dna_count_summed = np.convolve(dna_count_array,conv_filter,'valid')
    except:
        ## chromosome not in the bigwig file
        dna_count_summed = np.zeros(num_bins - input_len//stride + 1)

    total_dna_count_summed += [dna_count_summed]

assert len(gc_bin) == np.concatenate(total_dna_count_summed).shape[0]
gc_bin['dna_count'] = np.concatenate(total_dna_count_summed)
gc_bin.to_csv(output_prefix+'_all_gc_bins_with_dna_count.bed',sep='\t',index=False,header=None)

gc_bin_filtered_on_count_threshold = gc_bin[gc_bin['dna_count'] >= count_threshold]
gc_bin_filtered_on_count_threshold[[0,1,2,3]].to_csv(output_prefix+'_dna_count_%s.bed'%count_threshold,\
                                                    sep='\t',index=False,header=None)

