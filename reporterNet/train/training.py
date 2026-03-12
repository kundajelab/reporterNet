from reporterNet.generators.mpra_generator import *
from reporterNet.generators.starr_generator import * 
from reporterNet.model.mpra_model import *
from reporterNet.utils.argparsers import *
from reporterNet.utils.load_data import *
from reporterNet.utils.metrics_util import *
from tensorflow.keras.models import load_model
import keras
import pyfaidx
import pyBigWig
from tqdm import tqdm
import random
import os
import numpy as np
from tensorflow.keras.initializers import HeNormal,RandomNormal,GlorotUniform,GlorotNormal

seed_value=12345
os.environ['PYTHONHASHSEED']=str(seed_value)
random.seed(seed_value)
np.random.seed(seed_value)
tf.random.set_seed(seed_value)

def load_weights_from_transfer_model(mpra_model, chrombpnet_model,args):

    if args.conv1_kernel_size == 21:
        mpra_layer_name="conv_1"
        chrombpnet_layer_name="wo_bias_bpnet_1st_conv"
        mpra_model.get_layer(mpra_layer_name).set_weights(chrombpnet_model.get_layer(chrombpnet_layer_name).get_weights())
    else:
        print("not transfer the first layer")

    for i in range(1,9):
        mpra_layer_name="res_conv_%s"%i
        chrombpnet_layer_name="wo_bias_bpnet_%sconv"%i
        mpra_model.get_layer(mpra_layer_name).set_weights(chrombpnet_model.get_layer(chrombpnet_layer_name).get_weights())

    mpra_layer_name="main_counts_head_dev"
    dnase_layer_name="wo_bias_bpnet_logcount_predictions"
    mpra_model.get_layer(mpra_layer_name).set_weights(chrombpnet_model.get_layer(dnase_layer_name).get_weights())
    return mpra_model

PEAK_SCHEMA = ['chromo','start','end','name','score','strand','signalValue','pValue','qValue','summit']
def train():
    parser = train_argparser()
    args = parser.parse_args()
    assay_type = args.assay_type

    if assay_type == 'mpra':
        if args.mpra_table is None:
            raise ValueError("MPRA table must be specified for MPRA training")

        mpra_table = pd.read_csv(args.mpra_table,sep="\t")
        print(mpra_table.head())

        assert args.fold is not None
        train_df, vals_df, _ = load_dataset(mpra_table,args.fold,split_column=args.split_column)
        if args.flank_sequence_file is not None:
            assert args.upstream is None
            assert args.downstream is None
            flank_sequences = open(args.flank_sequence_file).readlines()

            flank_seq_dict = {}
            for seq in flank_sequences:
                seq = seq.strip()
                if seq[0] == '>':
                    header=seq[1:]
                    flank_seq_dict[header] = ""
                else:
                    flank_seq_dict[header] = flank_seq_dict[header] + seq

            upstream_sequence = flank_seq_dict['upstream'][-int(args.upstream_flank_size):]
            downstream_sequence = flank_seq_dict['downstream'][:int(args.downstream_flank_size)]
            args.upstream = upstream_sequence
            args.downstream = downstream_sequence
            print(args.upstream,args.downstream)     

        train_generator = mpra_generator(train_df,args.activity_column,args.sequence_column, args.input_seq_len,\
                                    batch_size=args.batch_size,positive_threshold=args.positive_threshold,\
                                    negative_threshold=args.negative_threshold,\
                                    positive_upsample_factor=args.positive_upsample_factor,\
                                    negative_upsample_factor=args.negative_upsample_factor,\
                                    upstream=args.upstream,downstream=args.downstream,\
                                    random_revcomp=args.reverse_complement)
                                    
        valid_generator = mpra_generator(vals_df,args.activity_column,args.sequence_column, args.input_seq_len,\
                                        batch_size=args.batch_size,upstream=args.upstream,\
                                    downstream=args.downstream,random_revcomp=args.reverse_complement)

    elif assay_type == 'starr': 
        assert args.rna_peak is not None
        assert args.dna_bigwig is not None
        assert args.rna_bigwig is not None
        assert args.bw_output_size is not None
        assert args.input_seq_len is not None

        if args.max_jittering is None:
            max_jittering = int(args.input_seq_len/2)
        else:
            max_jittering = int(args.max_jittering)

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

        if args.dna_peak is not None:
            dna_peak = args.dna_peak
            dna_peak = pd.read_csv(dna_peak,sep="\t",names=PEAK_SCHEMA, header=None)
            dna_peak['annotation'] = ['dna_peak' for i in range(len(dna_peak))]
            region_df = pd.concat([region_df,dna_peak],axis=0)

        if args.dna_nonpeak is not None:
            dna_nonpeak = args.dna_nonpeak
            dna_nonpeak = pd.read_csv(dna_nonpeak,sep="\t",names=PEAK_SCHEMA, header=None)
            dna_nonpeak = dna_nonpeak[dna_nonpeak['chromo'].isin(peak_chromo)]
            dna_nonpeak['annotation'] = ['dna_nonpeak' for i in range(len(dna_nonpeak))]
            region_df = pd.concat([region_df,dna_nonpeak],axis=0)

        print(region_df.head())
                                     
        ### split train/val/test
        train_df, vals_df, _ = load_dataset(region_df,args.fold)
        train_generator = starr_generator(dna_bigwig,rna_bigwig,\
                                         train_df, genome,\
                                         args.batch_size,args.bw_output_size,\
                                         args.input_seq_len,random_revcomp=args.reverse_complement,\
                                         rna_nonpeak_ratio=args.rna_nonpeak_ratio,dna_peak_ratio=args.dna_peak_ratio,\
                                         dna_nonpeak_ratio=args.dna_nonpeak_ratio,max_jittering=max_jittering,\
                                         dna_factor=args.dna_factor)
        
        valid_generator = starr_generator(dna_bigwig,rna_bigwig,\
                                         vals_df, genome,\
                                         args.batch_size,args.bw_output_size,\
                                         args.input_seq_len,shuffle=False,random_revcomp=args.reverse_complement,\
                                         rna_nonpeak_ratio=args.rna_nonpeak_ratio,dna_peak_ratio=args.dna_peak_ratio,\
                                         dna_nonpeak_ratio=args.dna_nonpeak_ratio,max_jittering=max_jittering,\
                                         dna_factor=args.dna_factor)
        
    else:
        raise ValueError("Assay type must be either MPRA or STARR")       
    
    dilation_rates = [int(x) for x in args.dilation_rates.split(',')]
    dropout_rate = args.dropout_rate

    model = ResNet(input_seq_len=args.input_seq_len,
                filters=args.num_filters,
                num_dilation_layers=args.num_dilation_layers,
                conv1_kernel_size=args.conv1_kernel_size,
                dilation_rates=dilation_rates,
                dropout_rate=dropout_rate,
                activation=args.activation,
                batch_norm=args.batch_norm,
                initializer=None)

    model.compile(tf.keras.optimizers.Adam(learning_rate=args.learning_rate), loss=['mse'],metrics=['mse',pearson_r])
    print(model.summary())

    if args.transfer_learning:
        transfer_model = args.transfer_model
        assert transfer_model is not None
        print("transfer learning from %s"%transfer_model)
        transfer_model = load_model(transfer_model)
        model=load_weights_from_transfer_model(model, transfer_model, args)

    callbacks=[
        keras.callbacks.EarlyStopping(monitor="val_pearson_r", patience=args.patience, \
                                    min_delta=0.0, restore_best_weights=True,mode='max')
    ]
    train_history = model.fit(train_generator,
        validation_data=valid_generator,
        epochs=args.max_epochs,
        shuffle=True,
        callbacks=callbacks,
    )

    train_loss = train_history.history['loss']
    val_loss = train_history.history['val_loss']
    epochs = range(1,len(train_loss)+1)
    plt.plot(epochs,train_loss,'b',label='Training loss')
    plt.plot(epochs,val_loss,'r',label='Validation loss')
    plt.title('Training and validation loss')
    plt.xlabel('Epochs')
    plt.ylabel('MSE Loss')
    plt.savefig(args.output_prefix + '.loss.png')
    with open(args.output_prefix + '.loss.txt', "w") as f:
        for i in range(len(train_loss)):
            f.write("Epoch%s\t%s\t%s\n"%(i+1,train_loss[i],val_loss[i]))
    f.close()
    #Save model
    output_prefix=args.output_prefix
    model_path = output_prefix + '.h5'
    model.save(model_path)

if __name__ == '__main__':
    train()