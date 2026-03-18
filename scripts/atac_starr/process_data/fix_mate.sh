#!/bin/bash
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --mem=256GB
#SBATCH --partition=akundaje,normal

module load biology
module load samtools
bam_file=$1
sorted_bam_file=$2
fixed_bam_file=$3

samtools sort -n $bam_file -o $sorted_bam_file
samtools fixmate -O bam $sorted_bam_file $fixed_bam_file
