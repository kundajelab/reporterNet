# ReporterNet predicts regulatory activity for sequences in diverse reporter assays and enables systematic comparative analysis of high throughput reporter assays
This repository contains the complete codebase for the ReporterNet manuscript, including data processing, model training, and evaluation, alongside motif calling, variant effect prediction, and all downstream analyses.

ReporterNet preprint: 
High-throughput reporter assays are widely used for directly measuring regulatory potential for candidate regulatory elements (cREs). There are several variations of reporter assays based on factors such as the chromatin context of the reporter constructs and the location of the test sequences.
Despite apparent similarities, different reporter assays often exhibit poor concordance of measured activity for matched sequences. Systematic comparison of these assays is challenging due to distinct input libraries and different experimental biases. Thus, the causal sequence syntax driving similarities and differences among these assays is not yet well understood. 
In this project, we trained ReporterNet, a convolutional neural network, on four varieties of reporter assays in the K562 cell line and systematically compared the resulting models in terms of genome-wide motif abundance and activity, predicted cCRE activities, and GWAS variant prioritization. Using ReporterNet, we uncovered consistent, assay-specific differences in TF motif landscapes, suggesting that the experimental design fundamentally impacts the reporter assay readouts. 


# Installation


# ReporterNet training 


# ReporterNet evaluation 

# ReporterNet interpretation


# How to Cite
If you are using ReporterNet in your work, please cite as follows:
