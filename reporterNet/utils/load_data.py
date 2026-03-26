import json
import pandas as pd
import numpy as np
from reporterNet.utils.one_hot import *

PEAK_SCHEMA = ['chromo','start','end','name','score','strand','signalValue','pValue','qValue','summit']
def load_sequences_from_df(genome,df, input_seq_len, upstream=None, downstream=None,format="bed"):
    sequences = []
    for val in df.values:
        if format == "bed":
            chromo, start, end = val[:3]
            start = int(start)
            end = int(end)
            seq = genome[chromo][start:end].seq
        else:
            seq_len_without_flank = (input_seq_len - len(upstream or "") - len(downstream or ""))
            assert format == "peak"
            chromo,start = val[:2]
            summit = val[-1]
            summit = start + summit
            start = summit - seq_len_without_flank // 2
            end = summit + seq_len_without_flank // 2
            seq = genome[chromo][start:end].seq

        if upstream is not None:
            seq = upstream + seq
        if downstream is not None:
            seq = seq + downstream
        try:
            assert len(seq) == input_seq_len
        except AssertionError:
            print("Error: sequence length mismatch")
            print(val)
            continue
        seq = seq.upper()
        sequences += [seq]
        
    sequences = dna_to_one_hot(sequences)
    return sequences

def load_sequences_from_mpra_df(df, seq_column, input_seq_len, upstream=None, downstream=None):
    sequences = []
    for i, row in df.iterrows():
        seq = row[seq_column]
        if upstream is not None:
            seq = upstream + seq
        if downstream is not None:
            seq = seq + downstream
        try:
            assert len(seq) <= input_seq_len
        except AssertionError:
            print("Error: sequence length greater than model input length")
            print(row)
            continue

        if len(seq) < input_seq_len:
            padding_len = input_seq_len - len(seq)
            seq = seq + "N" * padding_len
        seq = seq.upper()
        sequences += [seq]
        
    sequences = dna_to_one_hot(sequences)
    print(sequences.shape)
    return sequences

def load_dataset(mpra_data,fold,split_column="chromo"):
    fold=json.load(open(fold,"r"))

    train_split = fold["train"]
    val_split = fold["valid"]
    test_split = fold["test"]

    if split_column == "chromo":
        if "chromo" not in mpra_data.columns:
            mpra_data["chromo"] = mpra_data["chr"]
            mpra_data["chromo"]  = mpra_data["chromo"].apply(lambda x: 'chr' + str(x))
        train_df = mpra_data[mpra_data["chromo"].isin(train_split)]
        vals_df = mpra_data[mpra_data["chromo"].isin(val_split)]
        test_df = mpra_data[mpra_data["chromo"].isin(test_split)]
        print("number of training data:", len(train_df))
        print("number of validation data:", len(vals_df))
        print("number of test data:", len(test_df))
    else:
        train_df = mpra_data[mpra_data[split_column].isin(train_split)]
        vals_df = mpra_data[mpra_data[split_column].isin(val_split)]
        test_df = mpra_data[mpra_data[split_column].isin(test_split)]
        print("number of training data:", len(train_df))
        print("number of validation data:", len(vals_df))
        print("number of test data:", len(test_df))
    
    return train_df, vals_df, test_df

def load_and_filter_region(region_df,dna_bigwig, input_seq_len,dna_counts_cutoff=0,annotation="rna_peak"):
    region_df = pd.read_csv(region_df,sep="\t",names=PEAK_SCHEMA, header=None)
    region_df['annotation'] = [annotation for i in range(len(region_df))]

    if dna_counts_cutoff > 0:
        print("filter out regions with dna counts < ", dna_counts_cutoff)
        dna_counts=[]
        for i,row in region_df.iterrows():
            chromo,start,end = row[['chromo','start','end']]
            summit = (start + end)//2
            dc = dna_bigwig.values(chromo,summit-input_seq_len//2,summit + input_seq_len//2)
            dc = np.sum(np.nan_to_num(dc))
            dna_counts += [np.log2(dc+1)]
        region_df=region_df.drop(np.where(np.array(dna_counts) < dna_counts_cutoff)[0]).reset_index(drop=True)
    return region_df
