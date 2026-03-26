#!/bin/bash
#SBATCH --time=4:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=128GB
#SBATCH --partition=akundaje,owners,gpu
#SBATCH -C "GPU_CC:8.0|GPU_CC:8.9"

module load cuda/11.2.0 
module load cudnn/8.1.1.33
python run_lenti_prediction_cCRE.py $1