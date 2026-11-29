#!/bin/bash
#SBATCH --job-name=b750_final_12
#SBATCH -p hpxg
#SBATCH -N 1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --time=12:00:00
#SBATCH --output=slurm-%j.out
#SBATCH --exclude=n0373
set -eo pipefail
module load openmpi/5.0
source "$HOME/project/soft/orca/env.sh"
cd "$SLURM_SUBMIT_DIR"
(set -o noclobber; "$ORCA_DIR/orca" job.inp > job.out 2>&1)
