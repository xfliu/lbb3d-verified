#!/bin/bash
cd ~/App/lbbLcert/work/cor
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbLcert/env/bin/python; S=~/App/lbbLcert/work/v4/certL/lc_cert2.py
/usr/bin/time -v $PY $S certify --data ../lprism_L7.npz --kappa0 94/100 --procs 24 --diag 1 --cref 0 --classes 0000,0001,0010,0011 --lr 2 --epsc 0.15 --mu 2 --corrupt 0.01 --corr ../c94/corr_d1c0_{cls}_k94.npz --out corrupt_k94.json > corrupt_k94.log 2>&1
echo DONE > cor.done
