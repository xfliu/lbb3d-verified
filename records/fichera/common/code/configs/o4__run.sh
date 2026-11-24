#!/bin/bash
cd ~/App/lbbFichera/work/o4
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python; S=~/App/lbbFichera/code/certF/lc_cert2.py
CR=$1; CL=$2
/usr/bin/time -v $PY $S oracle --data ../d1/V4.npz --kappa0 87/100 --procs 32 --cref $CR --classes $CL --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --mu 2 --corr corr_V4_{cls}_k87_cr$CR.npz --out o4_V4_k87_cr$CR.json > o4_V4_k87_cr${CR}_$CL.log 2>&1
echo DONE > o4_$CR.done
