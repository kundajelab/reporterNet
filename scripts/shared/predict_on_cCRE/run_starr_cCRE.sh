#!/bin/bash
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=128GB
#SBATCH --partition=akundaje,gpu,owners

module load cuda/11.2.0 
module load cudnn/8.1.1.33
fold=$1
split=$2
model_type=$3
python run_starr_prediction_cCRE.py $fold $split $model_type
