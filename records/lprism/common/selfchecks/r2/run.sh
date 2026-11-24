#!/bin/bash
cd ~/App/lbbLcert/work/r2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbLcert/env/bin/python; S=~/App/lbbLcert/work/v4/certL/lc_cert2.py
/usr/bin/time -v $PY $S oracle --data ../lprism_L7.npz --kappa0 94/100 --procs 48 --diag 1 --cref 1 --classes 0010 --lr 2 --epsc 0.15 --mu 2 --corr corr_d1c1_{cls}_k94.npz --out or_d1c1_k94.json > or_d1c1_k94.log 2>&1
echo DONE > r2.done
