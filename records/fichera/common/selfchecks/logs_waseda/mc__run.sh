#!/bin/bash
# float Monte Carlo of the true Gram matrix, binding class Q0, certificate corrector (not a bound)
cd ~/App/lbbFichera/work/mc
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python; M=~/App/lbbFichera/code/certF/lc_mc.py
K=$1; TAG=$2; DATA=$3; CORR=$4; CL=$5
for SEED in 11 12; do
/usr/bin/time -v $PY $M --data $DATA --corr $CORR --cls $CL --kappa0 $K --cref 0 --npt 64 --procs 16 --mu 2 --seed $SEED --out mc_${TAG}_${CL}_s$SEED.json > mc_${TAG}_${CL}_s$SEED.log 2>&1
done
echo DONE > mc_${TAG}_${CL}.done
