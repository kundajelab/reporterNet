import numpy as np
import itertools
import pandas as pd
import sklearn
import tensorflow as tf
import math
import reporterNet.utils.one_hot as one_hot
from reporterNet.utils.seq_util import random_rev_comp

class mpra_generator(tf.compat.v2.keras.utils.Sequence):
    def __init__(self,df,activty_column,sequence_column,seq_length,\
                shuffle=True,batch_size=256,seed=42, random_revcomp=True, \
                positive_threshold=None,negative_threshold=None,
                positive_upsample_factor=1.0,negative_upsample_factor=1.0,
                upstream=None,downstream=None,seq_to_float=False):
        '''
        Arguments
        ---------
        df: pandas dataframe with columns for 'seq' and 'activity'
        activty_column: column name in df for oligo activity
        seq_length: length of sequence
        shuffle: whether to shuffle dataframe, default True
        seed: random seed, default 42
        random_revcomp: add random reverse complement to the sequence, default True
        neutral_ratio: ratio of netural to postive samples for upsample, default None
        negative_ratio: ratio of negative to postive samples for upsample, default None
        positive_threshold: threshold for positive samples, default None
        negative_threshold: threshold for negative samples, default None
        upstream: upstream sequence to add to the sequence, default None
        downstream: downstream sequence to add to the sequence, default None
        ---------
        '''
        self.df=df
        self.activty_column=activty_column
        self.sequence_column = sequence_column
        self.seq_length = seq_length
        self.shuffle=shuffle
        self.batch_size=batch_size
        self.seed=seed
        self.random_revcomp=random_revcomp
        self.positive_threshold=positive_threshold
        self.negative_threshold=negative_threshold
        self.positive_upsample_factor=positive_upsample_factor
        self.negative_upsample_factor=negative_upsample_factor
        self.upstream=upstream
        self.downstream=downstream
        self.seq_to_float=seq_to_float
        self.n = 0
        self.dim = 4
        

        if self.positive_upsample_factor != 1.0: 
            assert self.positive_threshold is not None
        if self.negative_upsample_factor != 1.0:
            assert self.negative_threshold is not None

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
            seq = self.upsampled_df.iloc[idx][self.sequence_column]
            if self.upstream is not None:
                seq = self.upstream + seq
            if self.downstream is not None:
                seq = seq + self.downstream
            assert len(seq) <= self.seq_length

            ### padd sequence with N to uniform length  
            if len(seq) < self.seq_length:
                seq = seq + 'N' * (self.seq_length - len(seq))

            batch_seq[i] = np.array([one_hot.dna_to_one_hot([seq])])
            Y[i] = self.upsampled_df.iloc[idx][self.activty_column]

        if self.random_revcomp:
            batch_seq=random_rev_comp(np.array(batch_seq,dtype=np.int32))
        else:
            batch_seq=np.array(batch_seq,dtype=np.int32)

        Y=np.array(Y,dtype=np.float32)
        assert not np.any(np.isnan(batch_seq))
        assert not np.any(np.isnan(Y))
        assert np.all(np.isfinite(batch_seq))
        assert np.all(np.isfinite(Y))
        if self.seq_to_float:
            batch_seq = np.array(batch_seq,dtype=np.float32)
        return batch_seq,Y
    
    def on_epoch_end(self):
        if self.positive_upsample_factor == 1.0 and self.negative_upsample_factor == 1.0:
            print("no upsampling applied")
            self.upsampled_df=self.df

        else:
            pos_examples=self.df[self.df[self.activty_column] >= self.positive_threshold]
            neutral_examples=self.df[(self.df[self.activty_column]>self.negative_threshold) & (self.df[self.activty_column] < self.positive_threshold)]
            negative_examples=self.df[self.df[self.activty_column] <= self.negative_threshold]
            
            pos_examples_len=len(pos_examples)
            neutral_examples_len=len(neutral_examples)
            negative_examples_len=len(negative_examples)

            print("number of positive examples:", pos_examples_len)
            print("number of neutral examples:", neutral_examples_len)
            print("number of negative examples:", negative_examples_len)

            assert len(self.df) == pos_examples_len + neutral_examples_len + negative_examples_len

            upsampled_pos_examples_len = int(pos_examples_len * self.positive_upsample_factor)
            if upsampled_pos_examples_len > len(pos_examples):
                pos_examples = pos_examples.sample(upsampled_pos_examples_len,replace=True)
            elif upsampled_pos_examples_len == len(pos_examples):
                pos_examples = pos_examples
            else:
                pos_examples = pos_examples.sample(upsampled_pos_examples_len)

            upsampled_negative_examples_len = int(negative_examples_len * self.negative_upsample_factor)
            if upsampled_negative_examples_len > len(negative_examples):
                negative_examples = negative_examples.sample(upsampled_negative_examples_len,replace=True)
            elif upsampled_negative_examples_len == len(negative_examples):
                negative_examples = negative_examples
            else:
                negative_examples = negative_examples.sample(upsampled_negative_examples_len)
   
            print("after upsampling:")
            print("number of positive examples:", len(pos_examples))
            print("number of neutral examples:", len(neutral_examples))
            print("number of negative examples:", len(negative_examples))

            upsampled_df = pd.concat([pos_examples,neutral_examples, negative_examples])
            upsampled_df = sklearn.utils.shuffle(upsampled_df)
            self.upsampled_df = upsampled_df

        self.indexes = np.arange(len(self.upsampled_df.index))
        if self.shuffle:
            np.random.seed(self.seed)
            np.random.shuffle(self.indexes)
            self.seed += 1
        
            

