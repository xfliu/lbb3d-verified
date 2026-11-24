#!/bin/bash
cd ~/App/lbbFichera/work/o3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python; S=~/App/lbbFichera/code/certF/lc_cert2.py
for K in 87 88; do
/usr/bin/time -v $PY $S oracle --data ../d1/V4.npz --kappa0 $K/100 --procs 16 --cref 0 --classes Q0 --lr 2 --lmaxc 3 --lmax 4 --epsc 0.15 --mu 2 --corr corr_V4_{cls}_k$K.npz --out o3_V4_k$K.json > o3_V4_k$K.log 2>&1
done
echo DONE > o3.done
