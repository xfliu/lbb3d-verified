#!/bin/bash
cd ~/App/lbbFichera/work/o7
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python; S=~/App/lbbFichera/code/certF/lc_cert2.py
/usr/bin/time -v $PY $S oracle --data ../d5/G2.npz --kappa0 169/200 --procs 30 --cref 0 --classes Q0,S1 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --mu 2 --corr corr_G2_{cls}_k845_lr2.npz --out o7_G2_k845_lr2.json > o7_G2_k845_lr2.log 2>&1
echo DONE > o7.done
