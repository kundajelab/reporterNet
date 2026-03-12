#from https://github.com/kundajelab/chrombpnet/blob/master/chrombpnet/training/utils/augment.py
import numpy as np

def random_rev_comp(seqs, frac=0.5):
    """
    Data augmentation: applies reverse complement randomly to a fraction of 
    sequences and labels.
    Assumes seqs are arranged in ACGT. Then ::-1 gives TGCA which is revcomp.
    NOTE: Performs in-place modification.
    """
    
    pos_to_rc = np.random.choice(range(seqs.shape[0]), 
            size=int(seqs.shape[0]*frac),
            replace=False)

    seqs[pos_to_rc] = seqs[pos_to_rc, ::-1, ::-1]
    return seqs
