#!/bin/bash
cd ~/App/lbbFichera/work/o5
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python; S=~/App/lbbFichera/code/certF/lc_cert2.py
/usr/bin/time -v $PY $S oracle --data ../d5/G2.npz --kappa0 85/100 --procs 16 --cref 0 --classes Q0,S1 --lr 2 --lmaxc 3 --lmax 4 --epsc 0.15 --mu 2 --corr corr_G2_{cls}_k85_c3.npz --out o5_G2_k85_c3.json > o5_G2_k85_c3.log 2>&1
echo DONE > o5.done
