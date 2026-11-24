#!/bin/bash
cd ~/App/lbbFichera/work/o6
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python; S=~/App/lbbFichera/code/certF/lc_cert2.py
K=$1
/usr/bin/time -v $PY $S oracle --data ../d5/G2.npz --kappa0 $K --procs 32 --cref 0 --classes Q0,S1 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --mu 2 --corr corr_G2_{cls}_k${K/\//_}_c4.npz --out o6_G2_k${K/\//_}_c4.json > o6_G2_k${K/\//_}_c4.log 2>&1
echo DONE > o6_${K/\//_}.done
