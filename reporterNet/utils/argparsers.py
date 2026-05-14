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
    """ Command line arguments for the shap script """
    parser = argparse.ArgumentParser(description="Run SHAP interpretation")
    
    # Reference params
    parser.add_argument('-g', '--reference_genome', type=str, required=True, help="Path to the reference genome file")

    # Input params
    parser.add_argument('--input_seq_len', type=int, required=True, help="Length of the input sequence to the model")
    parser.add_argument('-m', '--model', type=str, required=True, help="Path to the model file")
    parser.add_argument('-b', '--bed_file', type=str, required=True, help="Path to the bed file containing positions to interpret")
    parser.add_argument('-o', '--output_prefix', type=str, required=True, help="Destination prefix to store interpretation scores")
    
    # Optional params
    parser.add_argument('--corrected_score', action='store_true', help="Generate the shap score after bias correction")
    parser.add_argument('-sc', '--sequence_column', type=str, default='seq')
    parser.add_argument('-ac', '--activity_column', type=str)
    parser.add_argument('-it', '--interpretation_threshold', type=float, default=0)
    parser.add_argument('--num_shuffles', type=int, default=20, help="Number of dinucleotide shuffles per input sequence")
    parser.add_argument('--seed', type=int, default=20251109, help="Seed for NumPy RandomState used for shuffles")
    parser.add_argument('-u', '--upstream', type=str, help="Upstream sequence relative to the test sequence")
    parser.add_argument('-d', '--downstream', type=str, help="Downstream sequence relative to the test sequence")
    parser.add_argument('-f', '--input_format', type=str, default='bed', choices=['bed', 'peak', 'mpra_df'], help="Input format of the bed file")
    
    return parser


def variant_scoring_argparser():
    """ Command line arguments for variant scoring """
    parser = argparse.ArgumentParser(description="Run variant scoring")
    
    parser.add_argument("-l", "--list", type=str, required=True, help="TSV file containing list of variants to score")
    parser.add_argument("-g", "--genome", type=str, required=True, help="Genome fasta")
    parser.add_argument("-m", "--model", type=str, required=True, help="ChromBPNet model to use for variant scoring")
    parser.add_argument("-o", "--out_prefix", type=str, required=True, help="Path to store predictions; directory must exist")
    parser.add_argument("-s", "--chrom_sizes", type=str, required=True, help="Path to TSV file with chromosome sizes")
    
    parser.add_argument("-bs", "--batch_size", type=int, default=512, help="Batch size to use for the model")
    parser.add_argument("-il", "--input_len", type=int, default=200, help="Input length to use for the model")
    parser.add_argument("-sc", "--schema", type=str, default='chrombpnet', choices=['bed', 'plink', 'neuro-variants', 'chrombpnet', 'original'], help="Format for input variants")
    parser.add_argument("-n", "--num_shuf", type=int, default=10, help="Number of shuffled scores per SNP")
    parser.add_argument("-t", "--total_shuf", type=int, help="Total shuffled scores across all SNPs. Overrides --num_shuf")
    parser.add_argument("-r", "--random_seed", type=int, default=1234, help="Random seed for reproducibility")
    parser.add_argument("-fo", "--forward_only", action='store_true', help="Run variant scoring only on forward sequence")
    parser.add_argument("-u", "--upstream", type=str, help="Upstream sequence to append to the variant sequence")
    parser.add_argument("-d", "--downstream", type=str, help="Downstream sequence to append to the variant sequence")
    parser.add_argument("-c", "--corrected_score", action='store_true', help="Compute corrected score")
    parser.add_argument("-cs", "--chroms", nargs='+', help="List of chroms for variant score. Defaults to all in bed file.")
    parser.add_argument("--num_shuffles", type=int, default=20, help="Dinucleotide shuffles for interpretation scores")
    parser.add_argument("--seed", type=int, default=1234, help="Seed used to perform shuffles")

    return parser


def train_argparser():
    """ Command line arguments for model training """
    parser = argparse.ArgumentParser(description="Train model")

    # General / Data setup
    parser.add_argument("-spc", "--split_column", type=str, default='chromo', help="Column to split data into train/val/test")
    parser.add_argument("-a", "--assay_type", type=str, required=True, choices=['mpra', 'starr'], help="Assay type")
    parser.add_argument("-o", "--output_prefix", type=str, required=True, help="Output directory")
    parser.add_argument("-f", "--fold", type=str, help="Path to fold json file to split data")
    parser.add_argument("-i", "--input_seq_len", type=int, default=600, help="Input sequence length")
    parser.add_argument("-u", "--upstream", type=str, help="Upstream sequence relative to input oligo")
    parser.add_argument("-d", "--downstream", type=str, help="Downstream sequence relative to input oligo")
    parser.add_argument("-ff", "--flank_sequence_file", type=str, help="File to flanking sequences")
    parser.add_argument("-ufs", "--upstream_flank_size", type=int, default=0, help="Size of upstream flank")
    parser.add_argument("-dfs", "--downstream_flank_size", type=int, default=0, help="Size of downstream flank")
    parser.add_argument("-lf", "--loss_function", type=str, default='mse')
    
    # MPRA arguments
    mpra_parser = parser.add_argument_group('Arguments for MPRA')
    mpra_parser.add_argument("-tl", "--transfer_learning", action='store_true', help="Use transfer learning")
    mpra_parser.add_argument("-tm", "--transfer_model", type=str, help="Path to transfer learning model")
    mpra_parser.add_argument("-m", "--mpra_table", type=str, help="Path to MPRA table")
    mpra_parser.add_argument("-ac", "--activity_column", type=str, default='activity', help="Column name of the activity")
    mpra_parser.add_argument("-pt", "--positive_threshold", type=float, help="Threshold for positive samples")
    mpra_parser.add_argument("-nt", "--negative_threshold", type=float, help="Threshold for negative samples")
    mpra_parser.add_argument("-puf", "--positive_upsample_factor", type=float, default=1.0, help="Upsample factor for positive")
    mpra_parser.add_argument("-nuf", "--negative_upsample_factor", type=float, default=1.0, help="Upsample factor for negative")
    mpra_parser.add_argument("-sc", "--sequence_column", type=str, default='sequence', help="Column name of the sequence")
    mpra_parser.add_argument("-act", "--activation", type=str, default='relu', help="Activation function")
    mpra_parser.add_argument("-tfn", "--test_fold_number", type=int, help="Fold number to use as test set")
    mpra_parser.add_argument("-vfn", "--validation_fold_number", type=int, help="Fold number to use as val set")
    
    # STARR arguments
    starr_parser = parser.add_argument_group('Arguments for STARR')
    starr_parser.add_argument("-rp", "--rna_peak", type=str, help="Path to RNA peak file")
    starr_parser.add_argument("-rnp", "--rna_nonpeak", type=str, help="Path to RNA nonpeak file")
    starr_parser.add_argument("-dp", "--dna_peak", type=str, help="Path to DNA peak file")
    starr_parser.add_argument("-dnp", "--dna_nonpeak", type=str, help="Path to DNA nonpeak file")
    starr_parser.add_argument("-g", "--genome", type=str, help="Path to genome fasta file")
    starr_parser.add_argument("-db", "--dna_bigwig", type=str, help="Path to DNA bigwig file")
    starr_parser.add_argument("-rb", "--rna_bigwig", type=str, help="Path to RNA bigwig file")
    starr_parser.add_argument("-bs", "--bw_output_size", type=int, default=200, help="Output window to calculate RNA/DNA logFC")
    starr_parser.add_argument("-j", "--max_jittering", type=int, help="Maximum jittering on input sequence")
    starr_parser.add_argument("-dnaf", "--dna_factor", type=float, default=1.0, help="Factor to normalize DNA over RNA signal")
    starr_parser.add_argument("-ut", "--upthreshold", type=int, default=10, help="Percentile of peak counts for bias up threshold")
    starr_parser.add_argument("-lt", "--lowthreshold", type=int, default=50, help="Percentile of nonpeak counts for bias low threshold")
    starr_parser.add_argument("-dc", "--dna_counts_cutoff", type=float, default=0, help="Cutoff for DNA log2 counts")
    starr_parser.add_argument("-rnr", "--rna_nonpeak_ratio", type=float, help="Ratio of RNA nonpeak to peak samples for upsample")
    starr_parser.add_argument("-dpr", "--dna_peak_ratio", type=float, help="Ratio of DNA peak to RNA peak samples for upsample")
    starr_parser.add_argument("-dnr", "--dna_nonpeak_ratio", type=float, help="Ratio of DNA nonpeak to RNA peak samples for upsample")
    starr_parser.add_argument("-bc", "--bias_correction", action='store_true', help="Whether to use bias correction")
    starr_parser.add_argument("-bm", "--bias_model", type=str, help="Path to bias model")

    # Model arguments
    model_parser = parser.add_argument_group('Arguments for Model')
    model_parser.add_argument("-nf", "--num_filters", type=int, default=512, help="Number of filters")
    model_parser.add_argument("-ck", "--conv1_kernel_size", type=int, default=7, help="Conv1 kernel size")
    model_parser.add_argument("-b", "--batch_size", type=int, default=512, help="Batch size")
    model_parser.add_argument("-dr", "--dropout_rate", type=float, help="Dropout rate")
    model_parser.add_argument("-dl", "--dilation_rates", type=str, default="2,4,8,16,32,32,32,32", help="Dilation rates")
    model_parser.add_argument("-ndl", "--num_dilation_layers", type=int, default=8, help="Number of dilation layers")
    model_parser.add_argument("-e", "--max_epochs", type=int, default=100, help="Maximum epochs")
    model_parser.add_argument("-l", "--learning_rate", type=float, default=5e-4, help="Learning rate")
    model_parser.add_argument("-p", "--patience", type=int, default=8, help="Early stopping patience")
    model_parser.add_argument("-rc", "--reverse_complement", type=str2bool, default=True, help="Use reverse complement for training")
    model_parser.add_argument("-bn", "--batch_norm", type=str2bool, default=False, help="Use batch normalization")
    model_parser.add_argument("-mr", "--lambda_reg", type=float, default=0)

    return parser


def predict_argparser():
    """ Command line arguments for model prediction """
    parser = argparse.ArgumentParser(description="Run predictions")

    # General arguments
    parser.add_argument("-m", "--model_path", type=str, required=True, help="Path to the model file")
    parser.add_argument("-o", "--output_prefix", type=str, required=True, help="Path to output prediction prefix")
    parser.add_argument("-i", "--input_seq_len", type=int, required=True, help="Input sequence length")
    parser.add_argument("-at", "--assay_type", type=str, required=True, choices=['mpra', 'starr'], help="Assay type")
    
    parser.add_argument("-spc", "--split_column", type=str, default='chromo', help="Column to split data")
    parser.add_argument("-bd", "--bed_file", type=str, help="Path to bed file containing positions for prediction")
    parser.add_argument("-lf", "--loss_function", type=str, default='mse')
    parser.add_argument("-f", "--fold", type=str, help="Path to fold json file")
    parser.add_argument("-sc", "--sequence_column", type=str, default='sequence', help="Column name of the sequence")
    parser.add_argument("-u", "--upstream", type=str, help="Upstream sequence relative to input oligo")
    parser.add_argument("-d", "--downstream", type=str, help="Downstream sequence relative to input oligo")
    parser.add_argument("-ff", "--flank_sequence_file", type=str, help="File to flanking sequences")
    parser.add_argument("-ufs", "--upstream_flank_size", type=int, default=0, help="Size of upstream flank sequence")
    parser.add_argument("-dfs", "--downstream_flank_size", type=int, default=0, help="Size of downstream flank sequence")
    parser.add_argument("-a", "--activity_column", type=str, default='activity', help="Column name of the activity")
    parser.add_argument("-so", "--save_output", type=str2bool, default=True, help="Whether to save the output prediction")
    parser.add_argument("-b", "--batch_size", type=int, default=512, help="Batch size")
    parser.add_argument("-r", "--reverse_complement", type=str2bool, default=False, help="Use reverse complement for prediction")
    parser.add_argument("-c", "--corrected_score", action='store_true', help="Compute corrected score")
    parser.add_argument("-if", "--input_format", type=str, default='bed', choices=['bed', 'peak'], help="Input format of bed file")
    parser.add_argument("-dm", "--debug_mode", action='store_true', help="Enable debug mode")

    # MPRA arguments
    mpra_parser = parser.add_argument_group('Arguments for MPRA')
    mpra_parser.add_argument("-mt", "--mpra_table", type=str, help="Path to the MPRA table")

    # STARR arguments
    starr_parser = parser.add_argument_group('Arguments for STARR')
    starr_parser.add_argument("-rb", "--rna_bigwig", type=str, help="Path to RNA bigwig file")
    starr_parser.add_argument("-db", "--dna_bigwig", type=str, help="Path to DNA bigwig file")
    starr_parser.add_argument("-rp", "--rna_peak", type=str, help="Path to RNA peak file")
    starr_parser.add_argument("-rnp", "--rna_nonpeak", type=str, help="Path to RNA nonpeak file")
    starr_parser.add_argument("-dp", "--dna_peak", type=str, help="Path to DNA peak file")
    starr_parser.add_argument("-dnp", "--dna_nonpeak", type=str, help="Path to DNA nonpeak file")
    starr_parser.add_argument("-bs", "--bw_output_size", type=int, default=200, help="Output window to calculate RNA/DNA logFC")
    starr_parser.add_argument("-g", "--genome", type=str, help="Path to genome fasta file")
    starr_parser.add_argument("-dnaf", "--dna_factor", type=float, default=1.0, help="Factor to normalize DNA over RNA signal")
    starr_parser.add_argument("-dc", "--dna_counts_cutoff", type=float, default=0, help="Cutoff for DNA counts")
    starr_parser.add_argument("-udp", "--use_dna_peak", action='store_true', help="Use DNA peak regions for evaluation")
    starr_parser.add_argument("-udn", "--use_dna_nonpeak", action='store_true', help="Use DNA nonpeak regions for evaluation")

    return parser