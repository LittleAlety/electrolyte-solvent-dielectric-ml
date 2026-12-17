#!/bin/bash
#SBATCH --job-name=b750_retry
#SBATCH -p hpxg
#SBATCH -N 1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --time=12:00:00
#SBATCH --output=slurm-%A_%a.out
set -eo pipefail
module load openmpi/5.0
source "$HOME/project/soft/orca/env.sh"
ik=$(sed -n "$SLURM_ARRAY_TASK_ID p" "$SLURM_SUBMIT_DIR/joblist.txt")
test -n "$ik"
cd "$SLURM_SUBMIT_DIR/jobs/$ik"
(set -o noclobber; "$ORCA_DIR/orca" job.inp > job.out 2>&1)
