import argparse


def str2bool(v):
    """
    Helper to handle boolean arguments correctly.
    Allows passing 'True', 'False', 'yes', 'no', etc.
    """
    if isinstance(v, bool):
        return v
    if v.lower() in ('yes', 'true', 't', 'y', '1'):
        return True
    elif v.lower() in ('no', 'false', 'f', 'n', '0'):
        return False
    else:
        raise argparse.ArgumentTypeError('Boolean value expected.')
    
def interpretation_argparser():
    """ Command line arguments for the shap script

        Returns:
            argparse.ArgumentParser
    """
    
    parser = argparse.ArgumentParser()
    
    #reference params
    parser.add_argument('--reference_genome', '-g', type=str, required=True,
                        help="path to the reference genome file")

    # input params
    parser.add_argument('--input_seq_len', type=int, required=True,
                        help="the length of the input sequence to the model")

    parser.add_argument('--model', '-m', type=str, required=True,
                        help="the path to the model file")
    
    parser.add_argument('--bed_file', '-b', type=str, required=True,
                        help="the path to the bed file containing "
                        "positions at which the model should be interpreted")
    
    parser.add_argument('--corrected_score', action='store_true', required=False,
                        help="generate the shap score after bias correction")
        
    parser.add_argument('--sequence_column', '-sc', type=str, required=False,default='seq')

    parser.add_argument('--activity_column', '-ac', type=str, required=False)

    parser.add_argument('--interpretation_threshold', '-it', type=float, required=False,default=0)

    parser.add_argument('--num-shuffles', type=int,
                        help="the number of dinucleotide shuffles to perform "
                        "on each input sequence", default=20)   

    parser.add_argument('--seed', type=int,
                        help="seed to create a NumPy RandomState object used"
                        "for performing shuffles", default=20251109)  
    
    parser.add_argument('--output_prefix', '-o', type=str, required=True,
                        help="destination prefix to store the "
                        "interpretation scores")

    parser.add_argument("--upstream",'-u',type=str,required=False,
                        default=None, help='upstream sequence relative to the test sequence')
    
    parser.add_argument("--downstream",'-d',type=str,required=False,default=None,
                        help='downstream sequence relative to the test sequence')
                        
    parser.add_argument("--input_format",'-f',type=str,required=False,default='bed',choices=['bed','peak','mpra_df'],
                        help='input format of the bed file')
    return parser


def variant_scoring_argparser():
    parser = argparse.ArgumentParser()
    parser.add_argument("-l", "--list", type=str, required=True, 
                        help="TSV file containing list of variants to score")
    
    parser.add_argument("-g", "--genome", type=str, required=True, 
                        help="Genome fasta")
    
    parser.add_argument("-m", "--model", type=str, required=True,
                        help="ChromBPNet model to use for variant scoring")
    
    parser.add_argument("-o", "--out_prefix", type=str, required=True, 
                        help="Path to storing snp effect score predictions from the script, directory should already exist")
    
    parser.add_argument("-s", "--chrom_sizes", type=str, required=True, 
                        help="Path to TSV file with chromosome sizes")
    
    parser.add_argument("-bs", "--batch_size", type=int, default=512, 
                        help="Batch size to use for the model")
                        
    parser.add_argument("-il", "--input_len", type=int, default=200, 
                        help="Input length to use for the model")
    
    parser.add_argument("-sc", "--schema", type=str, choices=['bed', 'plink', 'neuro-variants', 'chrombpnet', 'original'], default='chrombpnet', 
                        help="Format for the input variants list")
    
    parser.add_argument("-n", "--num_shuf", type=int, default=10, 
                        help="Number of shuffled scores per SNP")
    
    parser.add_argument("-t", "--total_shuf", type=int, 
                        help="Total number of shuffled scores across all SNPs. Overrides --num_shuf")
    
    parser.add_argument("-r", "--random_seed", type=int, default=1234, 
                        help="Random seed for reproducibility when sampling")

    parser.add_argument("-fo", "--forward_only", action='store_true',
                         help="Run variant scoring only on forward sequence")

    parser.add_argument("-u", "--upstream", type=str, default=None, 
                        help="Upstream sequence to append to the variant sequence")

    parser.add_argument("-d", "--downstream", type=str, default=None, \
                        help="Downstream sequence to append to the variant sequence")

    parser.add_argument("-c", "--corrected_score", action='store_true', 
                        help="Compute corrected score")
    
    parser.add_argument('--chroms', '-cs', nargs='+',
                    help='''list of chroms on which the variant score will be computed. 
                            If not specified all chroms in input bed file will be computed''')
    
    parser.add_argument("--num_shuffles", type=int, default=20, 
                        help="the number of dinucleotide shuffles to perform to generate interpretation scores")
    
    parser.add_argument("--seed", type=int, default=1234,
                        help="seed used to perform shuffles")

    return parser


def train_argparser():
    parser = argparse.ArgumentParser()

    parser.add_argument("-spc", "--split_column", type=str, required=False, default='chromo',  help="the column to split the data into train/val/test")

    parser.add_argument("-a", "--assay_type", type=str, required=True, choices=['mpra', 'starr'], help="Assay type")

    parser.add_argument("-o", "--output_prefix", type=str, required=True, help="Output directory")

    parser.add_argument("-f","--fold",type=str,required=False,help="the path to the fold json file to split data into train/val/test")

    parser.add_argument("-i","--input_seq_len",type=int,required=False,default=600,help="input sequence length")

    parser.add_argument("-u","--upstream",type=str,required=False,default=None,help="upstream sequence relative to the input oligo sequence")

    parser.add_argument("-d","--downstream",type=str,required=False,default=None,help="downstream sequence relative to the input oligo sequence")

    parser.add_argument("-ff","--flank_sequence_file",type=str,required=False,default=None,help="file to the flanking sequences")

    parser.add_argument("-ufs","--upstream_flank_size",type=int,required=False,default=0,help="size of the upstream flank sequence")

    parser.add_argument("-dfs","--downstream_flank_size",type=int,required=False,default=0,help="size of the downstream flank sequence")

    parser.add_argument("-lf","--loss_function",type=str,required=False,default='mse')
    
    mpra_parser = parser.add_argument_group('arguments for mpra')

    mpra_parser.add_argument("-tl","--transfer_learning",action='store_true',required=False,default=False,help="whether to use transfer learning")

    mpra_parser.add_argument("-tm","--transfer_model",type=str,required=False,default=None,help="the path to the model used for transfer learning")

    mpra_parser.add_argument("-m","--mpra_table",type=str,required=False,help="the path to the MPRA table")

    mpra_parser.add_argument('-ac','--activity_column',type=str,required=False,default='activity',help="the column name of the activity")

    mpra_parser.add_argument('-pt','--positive_threshold',type=float,required=False,default=None,help="the threshold for positive samples")

    mpra_parser.add_argument('-nt','--negative_threshold',type=float,required=False,default=None,help="the threshold for negative samples")

    mpra_parser.add_argument('-puf','--positive_upsample_factor',type=float,required=False,default=1.0,help="the upsample factor for positive samples")

    mpra_parser.add_argument('-nuf','--negative_upsample_factor',type=float,required=False,default=1.0,help="the upsample factor for negative samples")

    mpra_parser.add_argument('-sc','--sequence_column',type=str,required=False,default='sequence',help="the column name of the sequence")

    mpra_parser.add_argument("-act","--activation",type=str,required=False,default='relu',help="activation function")

    ### specifically for benchmarking with the MPRA legNet model
    mpra_parser.add_argument('-tfn', '--test_fold_number',type=int,required=False,default=None,help="the fold number to use as test set")

    mpra_parser.add_argument('-vfn', '--validation_fold_number',type=int,required=False,default=None,help="the fold number to use as validation set")
    
    starr_parser = parser.add_argument_group('arguments for starr')

    starr_parser.add_argument("-rp","--rna_peak",type=str,required=False,default=None,help="the path to the rna peak file")

    starr_parser.add_argument("-rnp","--rna_nonpeak",type=str,required=False,default=None,help="the path to the rna nonpeak file")

    starr_parser.add_argument("-dp","--dna_peak",type=str,required=False,default=None,help="the path to the dna peak file")

    starr_parser.add_argument("-dnp","--dna_nonpeak",type=str,required=False,default=None,help="the path to the dna nonpeak file")

    starr_parser.add_argument("-g","--genome", type = str, required = False, default = None, help = "the path to the genome fasta file")

    starr_parser.add_argument("-db","--dna_bigwig",type=str,required=False,default=None,help="the path to the dna bigwig file")

    starr_parser.add_argument("-rb","--rna_bigwig",type=str,required=False,default=None,help="the path to the rna bigwig file")

    starr_parser.add_argument("-bs","--bw_output_size",type=int,required=False,default=200,help="the output window to calculate RNA/DNA logFC")

    starr_parser.add_argument("-j","--max_jittering",type=int,required=False,default=None,help="maximum jittering on input sequence")

    starr_parser.add_argument("-dnaf","--dna_factor",type=float,required=False,default=1,help="factor to normalize DNA signal over RNA signal")

    starr_parser.add_argument("-ut","--upthreshold",type=int,required=False,default=10,help="Percentile of peak counts used for determining up threshold for bias model training")

    starr_parser.add_argument("-lt","--lowthreshold",type=int,required=False,default=50,help="Percentile of nonpeak counts used for determining low threshold for bias model training")

    starr_parser.add_argument("-dc","--dna_counts_cutoff",type=float,required=False,default=0,help="cutoff for DNA log2 counts")

    starr_parser.add_argument("-rnr","--rna_nonpeak_ratio",type=float,required=False,default=None,help="the ratio of RNA nonpeak to RNA peak samples for upsample")

    starr_parser.add_argument("-dpr","--dna_peak_ratio",type=float,required=False,default=None,help="the ratio of DNA peak to RNA peak samples for upsample")

    starr_parser.add_argument("-dnr","--dna_nonpeak_ratio",type=float,required=False,default=None,help="the ratio of DNA nonpeak to RNA peak samples for upsample")

    starr_parser.add_argument("--bias-correction", "-bc", action='store_true',help="whether to use bias correction")

    starr_parser.add_argument("-bm","--bias_model",type=str,required=False,default=None,help="the path to the bias model")

    model_parser = parser.add_argument_group('arguments for model')

    model_parser.add_argument("-nf","--num_filters",type=int,required=False,default=512,help="number of filters")

    model_parser.add_argument("-ck", "--conv1_kernel_size",type=int,required=False,default=7,help="conv1 kernel size")

    model_parser.add_argument("-b","--batch_size",type=int,required=False,default=512,help="batch size")

    model_parser.add_argument("-dr","--dropout_rate",type=float,required=False,default=None,help="dropout rate")

    model_parser.add_argument("-dl","--dilation_rates",type=str,required=False,default="2,4,8,16,32,32,32,32",help="dilation rates")

    model_parser.add_argument("-ndl","--num_dilation_layers",type=int,required=False,default=8,help="number of dilation layers")

    model_parser.add_argument("-e","--max_epochs",type=int,required=False,default=100,help="number of maximum epochs")

    model_parser.add_argument("-l","--learning_rate",type=float,required=False,default=5e-4,help="learning rate")

    model_parser.add_argument("-p","--patience",type=int,required=False,default=8,help="early stopping patience")

    model_parser.add_argument("-rc","--reverse_complement",type=str2bool,required=False,default=True,help="whether to use reverse complement sequence for training")

    model_parser.add_argument("-bn","--batch_norm",type=str2bool,required=False,default=False,help="whether to use batch normalization")

    model_parser.add_argument("-mr","--lambda_reg",type=float,required=False,default=0)

    return parser

def predict_argparser():
    parser = argparse.ArgumentParser()

    parser.add_argument("-spc", "--split_column", type=str, required=False, default='chromo',  help="the column to split the data into train/val/test")

    parser.add_argument('--bed-file', '-bd', type=str, required=False,
                        help="the path to the bed file containing "
                        "positions at which the model should be predicted")
    parser.add_argument("-lf","--loss_function",type=str,required=False,default='mse')

    parser.add_argument("-m", "--model_path",type=str,required=True,help="the path to the model file")

    parser.add_argument("-o", "--output_prefix",type=str,required=True,help="the path to the output prediction prefix")

    parser.add_argument("-i", "--input_seq_len",type=int,required=True,help="input sequence length")
    
    parser.add_argument("-f", "--fold",type=str,required=False,help="the path to the fold json file to split data into train/val/test")

    parser.add_argument('-sc','--sequence_column',type=str,required=False,default='sequence',help="the column name of the sequence")

    parser.add_argument("-u", "--upstream",type=str,required=False,default=None,help="upstream sequence relative to the input oligo sequence")

    parser.add_argument("-d", "--downstream",type=str,required=False,default=None,help="downstream sequence relative to the input oligo sequence")

    parser.add_argument("-ff","--flank_sequence_file",type=str,required=False,default=None,help="file to the flanking sequences")

    parser.add_argument("-ufs","--upstream_flank_size",type=int,required=False,default=0,help="size of the upstream flank sequence")

    parser.add_argument("-dfs","--downstream_flank_size",type=int,required=False,default=0,help="size of the downstream flank sequence")
    
    parser.add_argument("-a", "--activity_column",type=str,required=False,default='activity',help="the column name of the activity")

    parser.add_argument("-at","--assay_type",type=str,required=True, choices=['mpra', 'starr'], help="Assay type")

    parser.add_argument("-so", "--save_output",type=str2bool,required=False,default=True,help="whether to save the output prediction")

    parser.add_argument("-b", "--batch_size",type=int,required=False,default=512,help="batch size")
    
    parser.add_argument("-r", "--reverse_complement",type=str2bool,required=False,default=False,help="whether to use reverse complement sequence for prediction and average forward and reverse prediction for evaluation")

    parser.add_argument("-c", "--corrected_score", action='store_true', 
                        help="Compute corrected score")
    
    parser.add_argument("--input-format",'-if',type=str,required=False,default='bed',choices=['bed','peak'],
                        help='input format of the bed file')
    
    parser.add_argument("-dm", "--debug_mode",action='store_true',help="debug_mode")

    mpra_parser = parser.add_argument_group('arguments for mpra')

    mpra_parser.add_argument("-mt", "--mpra_table",type=str,required=False,help="the path to the MPRA table")

    starr_parser = parser.add_argument_group('arguments for starr')

    starr_parser.add_argument("-rb", "--rna_bigwig",type=str,required=False,default=None,help="the path to the rna bigwig file")

    starr_parser.add_argument("-db", "--dna_bigwig",type=str,required=False,default=None,help="the path to the dna bigwig file")

    starr_parser.add_argument("-rp","--rna_peak",type=str,required=False,default=None,help="the path to the rna peak file")

    starr_parser.add_argument("-rnp","--rna_nonpeak",type=str,required=False,default=None,help="the path to the rna nonpeak file")

    starr_parser.add_argument("-dp","--dna_peak",type=str,required=False,default=None,help="the path to the dna peak file")

    starr_parser.add_argument("-dnp","--dna_nonpeak",type=str,required=False,default=None,help="the path to the dna nonpeak file")

    starr_parser.add_argument("-bs","--bw_output_size",type=int,required=False,default=200,help="the output window to calculate RNA/DNA logFC")

    starr_parser.add_argument("-g","--genome", type = str, required = False, default = None, help = "the path to the genome fasta file")

    starr_parser.add_argument("-dnaf","--dna_factor",type=float,required=False,default=1,help="factor to normalize DNA signal over RNA signal")

    starr_parser.add_argument("-dc","--dna_counts_cutoff",type=float,required=False,default=0,help="cutoff for DNA counts")

    starr_parser.add_argument("-udp","--use_dna_peak", action='store_true', required=False,help="whether to use dna peak regions for evaluation")

    starr_parser.add_argument("-udn","--use_dna_nonpeak", action='store_true', required=False,help="whether to use dna nonpeak regions for evaluation")


    return parser