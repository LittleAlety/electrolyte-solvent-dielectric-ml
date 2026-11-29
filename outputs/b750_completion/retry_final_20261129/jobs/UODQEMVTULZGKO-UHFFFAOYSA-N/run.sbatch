#!/bin/bash
#SBATCH --job-name=b750_final_21
#SBATCH -p hpxg
#SBATCH -N 1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --output=slurm-%j.out
set -eo pipefail
module load openmpi/5.0
source "$HOME/project/soft/orca/env.sh"
cd "$SLURM_SUBMIT_DIR"
(set -o noclobber; "$ORCA_DIR/orca" job.inp > job.out 2>&1)
