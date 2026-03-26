#!/bin/bash
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=128GB
#SBATCH --partition=akundaje,owners,gpu
#SBATCH -C "GPU_CC:8.0|GPU_CC:8.9"

module load hdf5/1.12.2
module load cuda/12.4.0 
python run_procap_prediction_cCRE.py $1 $2