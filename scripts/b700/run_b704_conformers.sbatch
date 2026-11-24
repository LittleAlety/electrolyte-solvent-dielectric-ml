#!/bin/bash
#SBATCH --partition=hpib
#SBATCH --job-name=b704_conformer
#SBATCH --output=output_%A_%a.out
#SBATCH --error=output_%A_%a.err
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G

# B704: r2SCAN-3c single-point for one conformer
# Usage: sbatch --array=1-<N> run_b704_batch.sh <joblist>

set -u
JOBS_DIR="$(pwd)/jobs"
JOBLIST="${1:-joblist.txt}"

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$JOBLIST")
if [ -z "$LINE" ]; then
    echo "No job at index ${SLURM_ARRAY_TASK_ID}"
    exit 0
fi

TARGET="$JOBS_DIR/$LINE"
INP="$TARGET/job.inp"
XYZ="$TARGET/geom.xyz"

if [ ! -f "$INP" ]; then
    echo "Missing input: $INP"
    exit 1
fi

module purge
module load openmpi/5.0

export ORCA_BIN="/home/pengqihang/project/soft/orca/orca"
export PATH="/home/pengqihang/project/soft/orca:\$PATH"

cd "$TARGET"
"$ORCA_BIN" "$INP" > job.out 2>&1
RC=$?
echo "orca_exit=$RC"

# Keep key outputs
if [ -f job.out ]; then
    grep -q 'ORCA TERMINATED NORMALLY' job.out && echo "STATUS=OK" || echo "STATUS=FAILED"
fi

exit $RC
