import pandas as pd
from tqdm import tqdm
from reporterNet.evaluation.variant_scoring.variant_generator import *
import numpy as np
from reporterNet.evaluation.shap_utils import * 
import shap

def generate_shap_dict(seqs, scores):
    assert(seqs.shape==scores.shape)
    assert(seqs.shape[2]==4)

    # construct a dictionary for the raw shap scores and the
    # the projected shap scores
    # MODISCO workflow expects one hot sequences with shape (None,4,inputlen)
    d = {
            'raw': {'seq': np.transpose(seqs, (0, 2, 1)).astype(np.int8)},
            'shap': {'seq': np.transpose(scores, (0, 2, 1)).astype(np.float16)},
            'projected_shap': {'seq': np.transpose(seqs*scores, (0, 2, 1)).astype(np.float16)}
        }

    return d

def get_pvals(obs, bg, tail):
    sorted_bg = np.sort(bg)
    if tail == 'right' or tail == 'both':
        rank_right = len(sorted_bg) - np.searchsorted(sorted_bg, obs, side='left')
        pval_right = (rank_right + 1) / (len(sorted_bg) + 1)
        if tail == 'right':
            return pval_right
    if tail == 'left' or tail == 'both':
        rank_left = np.searchsorted(sorted_bg, obs, side='right')
        pval_left = (rank_left + 1) / (len(sorted_bg) + 1)
        if tail == 'left':
            return pval_left
    assert tail == 'both'
    min_pval = np.minimum(pval_left, pval_right)
    pval_both = min_pval * 2

    return pval_both

def get_variant_schema(schema):
    var_SCHEMA = {'original': ['chr', 'pos', 'variant_id', 'allele1', 'allele2'],
                  'plink': ['chr', 'variant_id', 'ignore1', 'pos', 'allele1', 'allele2'],
                  'plink2': ['chr', 'variant_id', 'pos', 'allele1', 'allele2'],
                  'bed': ['chr', 'pos', 'end', 'allele1', 'allele2', 'variant_id'],
                  'chrombpnet': ['chr', 'pos', 'allele1', 'allele2', 'variant_id']}
    return var_SCHEMA[schema]

def get_valid_variants(chrom, pos, allele1, allele2, input_len, chrom_sizes_dict):
    valid_chrom = chrom in chrom_sizes_dict
    if valid_chrom:
        flank = input_len // 2
        lower_check = (pos - flank > 0)
        upper_check = (pos + flank <= chrom_sizes_dict[chrom])
        in_bounds = lower_check and upper_check
        # no_allele1_indel = (len(allele1) == 1)
        # no_allele2_indel = (len(allele2) == 1)
        # no_indel = no_allele1_indel and no_allele2_indel
        # valid_variant = valid_chrom and in_bounds and no_indel
        valid_variant = valid_chrom and in_bounds
        return valid_variant
    else:
        return False

def load_model_wrapper(model_file):
    # read .h5 model
    custom_objects = {"multinomial_nll": losses.multinomial_nll, "tf": tf}
    get_custom_objects().update(custom_objects)
    model = load_model(model_file, compile=False)
    print("model loaded succesfully")
    return model


def load_variant_table(table_path, schema):
    variants_table = pd.read_csv(table_path, header=None, sep='\t', names=get_variant_schema(schema))
    variants_table.drop(columns=[str(x) for x in variants_table.columns if str(x).startswith('ignore')], inplace=True)
    variants_table['chr'] = variants_table['chr'].astype(str)
    has_chr_prefix = any('chr' in x.lower() for x in variants_table['chr'].tolist())
    if not has_chr_prefix:
        variants_table['chr'] = 'chr' + variants_table['chr']
    if schema == "bed":
        variants_table['pos'] = variants_table['pos'] + 1
    return variants_table


def fetch_variant_predictions(model, variants_table, input_len, genome_fasta, batch_size, shuf=False, forward_only=False,upstream=None,downstream=None):
    variant_ids = []
    allele1_pred_activity = []
    allele2_pred_activity = []
    if not forward_only:
        revcomp_allele1_pred_activity = []
        revcomp_allele2_pred_activity = []

    # variant sequence generator
    var_gen = VariantGenerator(variants_table=variants_table,
                           input_len=input_len,
                           genome_fasta=genome_fasta,
                           batch_size=batch_size,
                           debug_mode=False,
                           shuf=shuf,
                           upstream=upstream,
                           downstream=downstream)

    for i in tqdm(range(len(var_gen))):

        batch_variant_ids, allele1_seqs, allele2_seqs = var_gen[i]
        revcomp_allele1_seqs = allele1_seqs[:, ::-1, ::-1]
        revcomp_allele2_seqs = allele2_seqs[:, ::-1, ::-1]

        allele1_batch_preds = model.predict(allele1_seqs, verbose=False)
        allele2_batch_preds = model.predict(allele2_seqs, verbose=False)
        if not forward_only:
            revcomp_allele1_batch_preds = model.predict(revcomp_allele1_seqs, verbose=False)
            revcomp_allele2_batch_preds = model.predict(revcomp_allele2_seqs, verbose=False)

        allele1_batch_preds=np.squeeze(allele1_batch_preds)
        allele2_batch_preds=np.squeeze(allele2_batch_preds)
        allele1_pred_activity.extend(allele1_batch_preds)
        allele2_pred_activity.extend(allele2_batch_preds)
        if not forward_only:
            revcomp_allele1_batch_preds=np.squeeze(revcomp_allele1_batch_preds)
            revcomp_allele2_batch_preds=np.squeeze(revcomp_allele2_batch_preds)
            revcomp_allele1_pred_activity.extend(revcomp_allele1_batch_preds)
            revcomp_allele2_pred_activity.extend(revcomp_allele2_batch_preds)

        variant_ids.extend(batch_variant_ids)

    variant_ids = np.array(variant_ids)
    allele1_pred_activity = np.array(allele1_pred_activity)
    allele2_pred_activity = np.array(allele2_pred_activity)

    if not forward_only:
        revcomp_allele1_pred_activity = np.array(revcomp_allele1_pred_activity)
        revcomp_allele2_pred_activity = np.array(revcomp_allele2_pred_activity)
        average_allele1_pred_activity = np.average([allele1_pred_activity,revcomp_allele1_pred_activity],axis=0)
        average_allele2_pred_activity = np.average([allele2_pred_activity,revcomp_allele2_pred_activity],axis=0)
        return variant_ids, average_allele1_pred_activity, average_allele2_pred_activity, \
            
    else:
        return variant_ids, allele1_pred_activity, allele2_pred_activity

def get_pvals(obs, bg, tail):
    sorted_bg = np.sort(bg)
    if tail == 'right' or tail == 'both':
        rank_right = len(sorted_bg) - np.searchsorted(sorted_bg, obs, side='left')
        pval_right = (rank_right + 1) / (len(sorted_bg) + 1)
        if tail == 'right':
            return pval_right
    if tail == 'left' or tail == 'both':
        rank_left = np.searchsorted(sorted_bg, obs, side='right')
        pval_left = (rank_left + 1) / (len(sorted_bg) + 1)
        if tail == 'left':
            return pval_left
    assert tail == 'both'
    min_pval = np.minimum(pval_left, pval_right)
    pval_both = min_pval * 2

    return pval_both

def create_shuffle_table(variants_table,random_seed=None,total_shuf=None, num_shuf=None):
    if total_shuf:
        if len(variants_table) > total_shuf:
            shuf_variants_table = variants_table.sample(total_shuf,
                                                        random_state=random_seed,
                                                        ignore_index=True,
                                                        replace=False)
        else:
            shuf_variants_table = variants_table.sample(total_shuf,
                                                        random_state=random_seed,
                                                        ignore_index=True,
                                                        replace=True) 
        shuf_variants_table['random_seed'] = np.random.permutation(len(shuf_variants_table))
    else:
        if num_shuf:
            total_shuf = len(variants_table) * num_shuf
            shuf_variants_table = variants_table.sample(total_shuf,
                                                        random_state=random_seed,
                                                        ignore_index=True,
                                                        replace=True)
            shuf_variants_table['random_seed'] = np.random.permutation(len(shuf_variants_table))
        else:
            ## empty dataframe
            shuf_variants_table = pd.DataFrame()
    return shuf_variants_table


def get_shap(model,input_seq,num_shuffles,seed):
    predictions = model.predict((input_seq))
    counts_model_input = model.input
    counts_input = input_seq

    model_counts_explainer = shap.explainers.deep.TFDeepExplainer(
        (counts_model_input, model.outputs[0]),
        shuffle_several_times(num_shuffles,seed),
        combine_mult_and_diffref=combine_mult_and_diffref)

    counts_shap_scores = model_counts_explainer.shap_values(
        counts_input, progress_message=100)
    return counts_shap_scores


def get_variant_shap(model, variants_table, out_prefix, input_len, genome_fasta, batch_size, num_shuffles, seed, shuf=False, upstream=None, downstream=None):
    """
    Computes SHAP scores for both alleles of variants provided in a variants table.
    
    Returns:
        variant_ids: Array of variant IDs.
        allele1_shap_dict: Formatted SHAP dictionary for the reference allele.
        allele2_shap_dict: Formatted SHAP dictionary for the alternate allele.
    """
    variant_ids = []
    allele1_shap_scores_list = []
    allele2_shap_scores_list = []
    allele1_seqs_list = []
    allele2_seqs_list = []
    var_gen = VariantGenerator(variants_table=variants_table,
                               input_len=input_len,
                               genome_fasta=genome_fasta,
                               batch_size=batch_size,
                               debug_mode=False,
                               shuf=shuf,
                               upstream=upstream,
                               downstream=downstream)

    for i in tqdm(range(len(var_gen)), desc="Calculating Variant SHAP"):
        batch_variant_ids, allele1_seqs, allele2_seqs = var_gen[i]

        # Calculate SHAP scores for both alleles using the provided get_shap function
        allele1_batch_shap = get_shap(model, allele1_seqs, num_shuffles, seed)
        allele2_batch_shap = get_shap(model, allele2_seqs, num_shuffles, seed)

        # Store variant IDs
        variant_ids.extend(batch_variant_ids)
        
        # Squeeze dimensions and append to lists
        allele1_shap_scores_list.append(np.squeeze(allele1_batch_shap))
        allele2_shap_scores_list.append(np.squeeze(allele2_batch_shap))
        
        # Keep track of the one-hot sequences for the MoDISco dictionary format
        allele1_seqs_list.append(allele1_seqs)
        allele2_seqs_list.append(allele2_seqs)

    # Aggregate lists into flat numpy arrays

    
    variant_ids = np.array(variant_ids)
    allele1_scores = np.concatenate(allele1_shap_scores_list, axis=0)
    allele2_scores = np.concatenate(allele2_shap_scores_list, axis=0)
    allele1_seqs = np.concatenate(allele1_seqs_list, axis=0)
    allele2_seqs = np.concatenate(allele2_seqs_list, axis=0)
    

    assert(allele1_seqs.shape==allele1_scores.shape)
    assert(allele2_seqs.shape==allele2_scores.shape)
    assert(allele1_seqs.shape==allele2_seqs.shape)
    assert(allele1_scores.shape==allele2_scores.shape)
    assert(allele1_seqs.shape[2]==4)
    assert(len(allele1_seqs==len(variant_ids)))
    
    shap_dict = {
        'raw': {'seq': np.concatenate((np.transpose(allele1_seqs, (0, 2, 1)).astype(np.int8),
                                        np.transpose(allele2_seqs, (0, 2, 1)).astype(np.int8)))},
        'shap': {'seq': np.concatenate((np.transpose(allele1_scores, (0, 2, 1)).astype(np.float16),
                                        np.transpose(allele2_scores, (0, 2, 1)).astype(np.float16)))},
        'projected_shap': {'seq': np.concatenate((np.transpose(allele1_seqs * allele1_scores, (0, 2, 1)).astype(np.float16),
                                                    np.transpose(allele2_seqs * allele2_scores, (0, 2, 1)).astype(np.float16)))},
        'variant_ids': np.concatenate((np.array(variant_ids), np.array(variant_ids))),
        'alleles': np.concatenate((np.array([0] * len(variant_ids)),
                                    np.array([1] * len(variant_ids))))}

    dd.io.save(''.join([out_prefix, ".variant_shap.h5"]),
                shap_dict,
                compression='blosc')

    print("DONE")

    return variant_ids, shap_dict