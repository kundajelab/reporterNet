#!/bin/bash
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=128GB
#SBATCH --partition=akundaje,owners,gpu

module load hdf5/1.12.2
module load cuda/12.4.0 
fold_number=$1
python interpretation_dnase_peak.py --fold_number=$fold_number
