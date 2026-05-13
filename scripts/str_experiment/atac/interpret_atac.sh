#!/bin/bash
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=256GB
#SBATCH --partition=akundaje,owners,gpu

module load cuda/11.2.0 
module load cudnn/8.1.1.33

fold_number=$1
split_number=$2
experiment=$3

python get_atac_interpretation.py ${fold_number} ${split_number} ${experiment}