#!/bin/bash
cd ~/App/lbbLcert/work/r4
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbLcert/env/bin/python; S=~/App/lbbLcert/work/v4/certL/lc_cert2.py
/usr/bin/time -v $PY $S oracle --data ../lprism_L7.npz --kappa0 93/100 --procs 24 --diag 1 --cref 1 --classes 0010 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.15 --mu 2 --corr corr_A2_{cls}_k93.npz --out or_A2_k93.json > or_A2_k93.log 2>&1
echo DONE > rA2.done
