#!/bin/bash
cd ~/App/lbbFichera/work/o2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python; S=~/App/lbbFichera/code/certF/lc_cert2.py
V=$1
/usr/bin/time -v $PY $S oracle --data ../d1/$V.npz --kappa0 9/10 --procs 16 --cref 0 --classes S0,S1,Q0,Q1 --lr 2 --lmaxc 3 --lmax 4 --epsc 0.15 --mu 2 --corr corr_${V}_{cls}_k90.npz --out o2_${V}_k90.json > o2_${V}_k90.log 2>&1
echo DONE > $V.done
