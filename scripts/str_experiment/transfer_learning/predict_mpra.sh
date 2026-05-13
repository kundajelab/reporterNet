#!/bin/bash
#!/bin/bash
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=60GB
#SBATCH --partition=akundaje,owners,gpu
#SBATCH --constraint="GPU_GEN:VLT|GPU_GEN:AMP|GPU_GEN:LOV"
module load cuda/11.2.0 
module load cudnn/8.1.1.33
module load pango

fold_number=$1
experiment=$2

python get_mpra_prediction_full_library.py ${fold_number} ${experiment}
