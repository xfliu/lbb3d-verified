#!/bin/bash
cd ~/App/lbbFichera/work/o1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python; S=~/App/lbbFichera/code/certF/lc_cert2.py
/usr/bin/time -v $PY $S oracle --data ../t1.npz --kappa0 9/10 --procs 16 --cref 0 --classes S1,Q0 --lr 2 --lmaxc 3 --lmax 4 --epsc 0.15 --mu 2 --corr corr_t1_{cls}_k90.npz --out o1_t1_k90.json > o1_t1_k90.log 2>&1
echo DONE > o1.done
