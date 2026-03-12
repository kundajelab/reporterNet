import numpy as np
import itertools
import pandas as pd
import tensorflow as tf
import math
import random
from reporterNet.utils.seq_util import random_rev_comp
import reporterNet.utils.one_hot as one_hot

class starr_generator(tf.compat.v2.keras.utils.Sequence):
    def __init__(self, dna_bw, rna_bw, region_df, genome, batch_size, bw_output_size, seq_length, \
                 shuffle=True, seed=42, random_revcomp=True, rna_nonpeak_ratio=None, \
                    dna_peak_ratio=None, dna_nonpeak_ratio = None, \
                    max_jittering=None, dna_factor=None, peak_offset=None,nonpeak_offset=None):
        '''
        Arguments:
        ---------
        dna_bw: bigwig file for DNA signal
        rna_bw: bigwig file for RNA signal
        region_df: pandas dataframe with RNA peak, RNA non-peak and DNA peak in narrowpeak format
        genome: genome fasta file
        batch_size: batch size
        bw_output_size: output window to calculate RNA/DNA logFC
        seq_length: input sequence length
        shuffle: whether to shuffle dataframe, default True
        seed: random seed, default 42
        random_revcomp: add random reverse complement to the sequence, default True
        rna_nonpeak_ratio: ratio of RNA non-peak to RNA peak samples for upsample, default None
        dna_peak_ratio: ratio of DNA peak to RNA peak samples for upsample, default None
        max_jittering: maximum jittering on input sequence, default None
        dna_factor: factor to normalize DNA signal, default None
        ---------
        '''
        self.dna_bw = dna_bw
        self.rna_bw = rna_bw
        self.df = region_df
        self.genome=genome
        self.batch_size=batch_size
        self.bw_output_size=bw_output_size
        self.seq_length=seq_length
        self.shuffle=shuffle
        self.seed = seed
        self.random_revcomp=random_revcomp
        self.rna_nonpeak_ratio=rna_nonpeak_ratio
        self.dna_peak_ratio=dna_peak_ratio
        self.dna_nonpeak_ratio=dna_nonpeak_ratio
        self.max_jittering = max_jittering
        self.dna_factor = dna_factor
        self.dim = 4
        self.bw_flank_size = self.bw_output_size//2
        self.peak_offset = peak_offset
        self.nonpeak_offset = nonpeak_offset
        self.on_epoch_end()

    def __len__(self):
        # Return the number of batches of the dataset
        return math.ceil(len(self.upsampled_df.index)/self.batch_size)
    
    def __next__(self):
        # Get one batch of data
        data = self.__getitem__(self.n)
        # Batch index
        self.n += 1
        # If we have processed the entire dataset then
        if self.n >= self.__len__():
            self.on_epoch_end()
            self.n = 0
        return data
    
    def __getitem__(self, index):
        '''return one batch of data
            input: sequence (Batch_size x seq_length x 4)
            output: activity (Batch_size x 1)
        '''
                    
        # Generate indexes of the batch
        if (index+1)*self.batch_size > len(self.indexes):
            end = len(self.indexes)
            batch_size = end - index * self.batch_size
        else:
            batch_size = self.batch_size
            end = (index + 1) * self.batch_size
        indexes = self.indexes[index*self.batch_size:end]
        batch_seq = np.empty((batch_size, self.seq_length, self.dim))
        Y = np.empty((batch_size, 1))

        for i, idx in enumerate(indexes):
            current_row = self.upsampled_df.iloc[idx]
            if current_row['annotation'] == "rna_peak":
                if self.max_jittering is None:
                    jittering = 0
                else:
                    jittering = random.randint(-self.max_jittering,self.max_jittering)
            else:
                jittering = 0

            chromo, start, summit = current_row[0],current_row[1],current_row[9]
            summit = int(start + summit + jittering)
            seq_start = summit - self.seq_length//2
            seq_end = summit + self.seq_length//2
            fseq = self.genome[chromo][seq_start:seq_end].seq
            assert len(fseq) == self.seq_length
            try:
                dna_count = self.dna_bw.values(chromo,summit-self.bw_flank_size,summit+self.bw_flank_size)
                rna_count = self.rna_bw.values(chromo,summit-self.bw_flank_size,summit+self.bw_flank_size)
            except:
                print("error in fetching bigwig values:",current_row)
                raise
        
            dna_count = sum(np.nan_to_num(dna_count))
            rna_count = sum(np.nan_to_num(rna_count))

            if self.dna_factor is not None:
                dna_count = dna_count/self.dna_factor
            logfoldchange = np.log2(rna_count+1) - np.log2(dna_count+1)

            if self.peak_offset is not None:
                assert self.nonpeak_offset is not None
                if current_row['annotation'] == 'rna_peak':
                    logfoldchange = logfoldchange-self.peak_offset
                else:
                    assert current_row['annotation'] == 'rna_nonpeak'
                    logfoldchange = logfoldchange-self.nonpeak_offset
        
            batch_seq[i] = np.array([one_hot.dna_to_one_hot([fseq])])
            Y[i] = logfoldchange

        if self.random_revcomp:
            batch_seq = random_rev_comp(np.array(batch_seq, dtype=np.int32))
        else:
            batch_seq = np.array(batch_seq, dtype=np.int32)
        Y = np.array(Y, dtype=np.float32)
        assert not np.any(np.isnan(batch_seq))
        assert not np.any(np.isnan(Y))
        assert np.all(np.isfinite(batch_seq))
        assert np.all(np.isfinite(Y))
        return batch_seq,Y

    def on_epoch_end(self):
        if self.rna_nonpeak_ratio is None and self.dna_peak_ratio is None and self.dna_nonpeak_ratio is None:
            self.upsampled_df=self.df

        else:
            rna_peak_examples = self.df[self.df['annotation'] == "rna_peak"]
            rna_nonpeak_examples = self.df[self.df['annotation'] == "rna_nonpeak"]
            dna_peak_examples = self.df[self.df['annotation'] == "dna_peak"]
            dna_nonpeak_examples = self.df[self.df['annotation'] == "dna_nonpeak"]

            rna_peak_examples_len=len(rna_peak_examples)
            rna_nonpeak_examples_len=len(rna_nonpeak_examples)
            dna_peak_examples_len=len(dna_peak_examples)
            dna_nonpeak_examples_len=len(dna_nonpeak_examples)

            if self.rna_nonpeak_ratio is not None:
                upsampled_rna_nonpeak_examples_len = rna_peak_examples_len * self.rna_nonpeak_ratio
            else:
                upsampled_rna_nonpeak_examples_len = rna_nonpeak_examples_len
            if self.dna_peak_ratio is not None:
                upsampled_dna_peak_examples_len =  rna_peak_examples_len * self.dna_peak_ratio
            else:
                upsampled_dna_peak_examples_len = dna_peak_examples_len
            if self.dna_nonpeak_ratio is not None:
                upsampled_dna_nonpeak_examples_len =  rna_peak_examples_len * self.dna_nonpeak_ratio
            else:
                upsampled_dna_nonpeak_examples_len = dna_nonpeak_examples_len

            if upsampled_rna_nonpeak_examples_len > rna_nonpeak_examples_len:
                rna_nonpeak_examples = rna_nonpeak_examples.sample(int(upsampled_rna_nonpeak_examples_len), replace=True)
            else:
                rna_nonpeak_examples = rna_nonpeak_examples.sample(int(upsampled_rna_nonpeak_examples_len))

            if upsampled_dna_peak_examples_len > dna_peak_examples_len:
                dna_peak_examples = dna_peak_examples.sample(int(upsampled_dna_peak_examples_len), replace=True)
            else:
                dna_peak_examples = dna_peak_examples.sample(int(upsampled_dna_peak_examples_len))

            if upsampled_dna_nonpeak_examples_len > dna_nonpeak_examples_len:
                dna_nonpeak_examples = dna_nonpeak_examples.sample(int(upsampled_dna_nonpeak_examples_len), replace=True)
            else:
                dna_nonpeak_examples = dna_nonpeak_examples.sample(int(upsampled_dna_nonpeak_examples_len))

            print("number of rna peak examples:", len(rna_peak_examples))
            print("number of rna non peak examples:", len(rna_nonpeak_examples))
            print("number of dna peak examples:", len(dna_peak_examples))
            print("number of dna nonpeak examples:", len(dna_nonpeak_examples))
            
            upsampled_df = pd.concat([rna_peak_examples, rna_nonpeak_examples, dna_peak_examples, dna_nonpeak_examples])
            self.upsampled_df = upsampled_df

        self.indexes = np.arange(len(self.upsampled_df.index))
        if self.shuffle:
            np.random.seed(self.seed)
            np.random.shuffle(self.indexes)
            self.seed += 1



