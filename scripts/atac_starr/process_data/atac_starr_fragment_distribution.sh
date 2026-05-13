#!/bin/bash
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=8
#SBATCH --ntasks=1
#SBATCH --mem=256GB
#SBATCH --partition=akundaje,normal

python atac_starr_fragment_distribution.py


