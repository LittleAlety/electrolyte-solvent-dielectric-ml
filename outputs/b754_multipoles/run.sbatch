#!/bin/bash
#SBATCH --job-name=b754_quad_v751
#SBATCH -p hpxg
#SBATCH -N 1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH --output=slurm-%A_%a.out
set -eo pipefail
module load openmpi/5.0
source "$HOME/project/soft/orca/env.sh"
key=$(sed -n "${SLURM_ARRAY_TASK_ID}p" joblist.txt)
test -n "$key"
cd "$key"
(set -o noclobber; "$ORCA_DIR/orca" job.inp > job.out 2>&1)
