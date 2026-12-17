#!/bin/bash
#SBATCH --job-name=d05xtb
#SBATCH -p hpxg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --time=00:40:00
set -e
source ~/project/soft/xtb/env.sh
cd "$SLURM_SUBMIT_DIR"
out=xtb_results.csv
echo 'xyz,energy_hartree,status' > $out
for f in $(find sys* -name '*.xyz' | sort); do
  d=$(dirname $f); b=$(basename $f .xyz); work=${d}/${b}_calc; mkdir -p $work
  cp $f $work/coord.xyz
  (cd $work && xtb coord.xyz --gfn 2 --chrg 0 --uhf 0 > xtb.out 2>&1)
  e=$(grep 'TOTAL ENERGY' $work/xtb.out | tail -1 | awk '{print $4}')
  echo "$f,$e,ok" >> $out
done
