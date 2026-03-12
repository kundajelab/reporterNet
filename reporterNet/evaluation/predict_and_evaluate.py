from reporterNet.generators.mpra_generator import * 
from reporterNet.model.mpra_model import *
from reporterNet.generators.starr_generator import *
from reporterNet.utils.argparsers import *
from reporterNet.utils.load_data import *
from reporterNet.utils.metrics_util import *
import keras
from tqdm import tqdm
import pyfaidx
import pyBigWig

PEAK_SCHEMA = ['chromo','start','end','name','score','strand','signalValue','pValue','qValue','summit']

def run_prediction(model,generator,reverse_complement):
    labels = []
    predictions = []
    if reverse_complement:
        rev_predictions = []
    for i in tqdm(range(len(generator))):
        x, y = generator[i]
        labels.extend(y)
        predictions.extend(model.predict(x))
        ### predict for reverse complement
        if reverse_complement:
            rev_predictions.extend(model.predict(x[::, ::-1, ::-1]))

    if reverse_complement:
        predictions = np.average([predictions,rev_predictions],axis=0)

    labels=np.squeeze(np.array(labels))
    predictions=np.squeeze(np.array(predictions))
    return labels,predictions

def evaluate_starr_performance(df, args, splitname='test'):
    def evaluate_subset(annotation_name):
        subset_df = df[df["annotation"] == annotation_name]
        
        # Prevent errors if a specific annotation is missing from the subset
        if subset_df.empty:
            return
            
        labels = subset_df["labels"].to_numpy().squeeze()
        predictions = subset_df["predictions"].to_numpy().squeeze()
        
        out_prefix = f"{args.output_prefix}_{annotation_name}_{splitname}"
        perf_name = f"{annotation_name}_{splitname}_performance"
        
        spearman_cor, pearson_cor, mse = counts_metrics(labels, predictions, out_prefix, perf_name)
        performance_metrics[f"{annotation_name}_spearman"] = spearman_cor
        performance_metrics[f"{annotation_name}_pearson"] = pearson_cor
        performance_metrics[f"{annotation_name}_mse"] = mse
        return performance_metrics

    # 1. Overall performance
    performance_metrics = {}
    overall_labels = df["labels"].to_numpy()
    overall_preds = df["predictions"].to_numpy()
    
    spearman, pearson, mse = counts_metrics(overall_labels, overall_preds, f"{args.output_prefix}_{splitname}", f"{splitname}_performance")
    performance_metrics['spearman'] = spearman
    performance_metrics['pearson'] = pearson
    performance_metrics['mse'] = mse
    # 2. RNA Peak performance (always evaluated)
    evaluate_subset("rna_peak")

    # 3. DNA Peak performance
    if getattr(args, 'dna_peak', None) is not None and getattr(args, 'use_dna_peak', False):
        performance_metrics = evaluate_subset("dna_peak")
        

    # 4. RNA Nonpeak performance
    if getattr(args, 'rna_nonpeak', None) is not None:
        performance_metrics = evaluate_subset("rna_nonpeak")
    
    # 5. DNA Nonpeak performance
    if getattr(args, 'dna_nonpeak', None) is not None and getattr(args, 'use_dna_nonpeak', False):
        performance_metrics = evaluate_subset("dna_nonpeak")

    # 6. Save output
    if getattr(args, 'save_output', False):
        output_file = f"{args.output_prefix}_{splitname}_predictions.tsv"
        df.to_csv(output_file, sep="\t", index=False)
    return performance_metrics

def predict():
    parser = predict_argparser()
    args = parser.parse_args()
    
    model_path=args.model_path
    model = keras.models.load_model(model_path,custom_objects={"pearson_r": pearson_r},compile=False)

    reverse_complement = args.reverse_complement
    if reverse_complement:
        print("Using reverse complement sequence for prediction and average forward and reverse prediction for evaluation")

    if args.assay_type == "mpra":
        assert args.mpra_table is not None
        mpra_table = pd.read_csv(args.mpra_table,sep="\t")
        _, val_df, test_df = load_dataset(mpra_table,args.fold,split_column=args.split_column)


        test_generator = mpra_generator(test_df,args.activity_column,args.sequence_column, args.input_seq_len,\
                                    batch_size=args.batch_size,upstream=args.upstream,\
                                    downstream=args.downstream,shuffle=False,\
                                    random_revcomp=False)
        
        val_generator =  mpra_generator(val_df,args.activity_column,args.sequence_column, args.input_seq_len,\
                                    batch_size=args.batch_size,upstream=args.upstream,\
                                    downstream=args.downstream,shuffle=False,\
                                    random_revcomp=False)
        
        test_labels,test_predictions = run_prediction(model,test_generator,reverse_complement)
        val_labels,val_predictions = run_prediction(model,val_generator,reverse_complement)

        test_spearman_cor, test_pearson_cor, test_mse = counts_metrics(test_labels,test_predictions,args.output_prefix,"test_performance")
        val_spearman_cor, val_pearson_cor, val_mse = counts_metrics(val_labels,val_predictions,args.output_prefix,"val_performance")
        if args.save_output:
            test_df['predictions']=test_predictions
            test_df.to_csv(args.output_prefix+"_test_predictions.tsv",sep="\t",index=False)

            val_df['predictions']=val_predictions
            val_df.to_csv(args.output_prefix+"_val_predictions.tsv",sep="\t",index=False)

            with open(args.output_prefix + "_metrics.txt", "w") as f:
                f.write(f"Test Spearman: {test_spearman_cor}\n")
                f.write(f"Test Pearson: {test_pearson_cor}\n")
                f.write(f"Test MSE: {test_mse}\n\n")
                f.write(f"Val Spearman: {val_spearman_cor}\n")
                f.write(f"Val Pearson: {val_pearson_cor}\n")
                f.write(f"Val MSE: {val_mse}\n")


    elif args.assay_type == "starr":
        assert args.rna_bigwig is not None
        assert args.dna_bigwig is not None
        assert args.rna_peak is not None

        dna_bigwig = pyBigWig.open(args.dna_bigwig)
        rna_bigwig = pyBigWig.open(args.rna_bigwig)
        genome = pyfaidx.Fasta(args.genome)

        region_df = load_and_filter_region(args.rna_peak,dna_bigwig, args.input_seq_len,args.dna_counts_cutoff)
        peak_chromo = region_df['chromo'].unique()
        if args.rna_nonpeak is not None:
            rna_nonpeak = args.rna_nonpeak
            rna_nonpeak = pd.read_csv(rna_nonpeak,sep="\t",names=PEAK_SCHEMA)
            rna_nonpeak = rna_nonpeak[rna_nonpeak['chromo'].isin(peak_chromo)]
            rna_nonpeak['annotation'] = ['rna_nonpeak' for i in range(len(rna_nonpeak))]
            region_df = pd.concat([region_df,rna_nonpeak],axis=0)

        if args.dna_peak is not None and args.use_dna_peak:
            dna_peak = args.dna_peak
            dna_peak = pd.read_csv(dna_peak,sep="\t",names=PEAK_SCHEMA, header=None)
            dna_peak['annotation'] = ['dna_peak' for i in range(len(dna_peak))]
            region_df = pd.concat([region_df,dna_peak],axis=0)

        if args.dna_nonpeak is not None and args.use_dna_nonpeak:
            dna_nonpeak = args.dna_nonpeak
            dna_nonpeak = pd.read_csv(dna_nonpeak,sep="\t",names=PEAK_SCHEMA, header=None)
            dna_nonpeak = dna_nonpeak[dna_nonpeak['chromo'].isin(peak_chromo)]
            dna_nonpeak['annotation'] = ['dna_nonpeak' for i in range(len(dna_nonpeak))]
            region_df = pd.concat([region_df,dna_nonpeak],axis=0)
        print(region_df.head())

        _, val_df, test_df = load_dataset(region_df,args.fold)

        val_generator = starr_generator(dna_bigwig,rna_bigwig,\
                        val_df, genome,\
                        args.batch_size,args.bw_output_size,\
                        args.input_seq_len,random_revcomp=False,\
                        dna_factor=args.dna_factor,\
                        max_jittering=None,shuffle=False)

        test_generator = starr_generator(dna_bigwig,rna_bigwig,\
                                        test_df, genome,\
                                        args.batch_size,args.bw_output_size,\
                                        args.input_seq_len,random_revcomp=False,\
                                        dna_factor=args.dna_factor,\
                                        max_jittering=None,shuffle=False)
                      
        test_labels,test_predictions = run_prediction(model,test_generator,reverse_complement)
        test_df['predictions']=test_predictions
        test_df['labels']=test_labels
        test_performance_metrics = evaluate_starr_performance(df=test_df,args=args,splitname='test')
        val_labels,val_predictions = run_prediction(model,val_generator,reverse_complement)
        val_df['predictions']=val_predictions
        val_df['labels']=val_labels
        val_performance_metrics = evaluate_starr_performance(df=val_df,args=args,splitname='val')
        with open(args.output_prefix + "_metrics.txt", "w") as f:
            f.write("Test Performance:\n")
            for metric, value in test_performance_metrics.items():
                f.write(f"{metric}: {value}\n")
            f.write("\nValidation Performance:\n")
            for metric, value in val_performance_metrics.items():
                f.write(f"{metric}: {value}\n")


    else:
        raise ValueError("Assay type not recognized, must be mpra or starr")

if __name__ == '__main__':
    predict()
