#!/bin/bash
cd ~/App/lbbLcert/work/v5chk
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbLcert/env/bin/python; S=~/App/lbbLcert/work/v5/certL/lc_cert2.py
/usr/bin/time -v $PY $S certify --data ../lprism_L7.npz --kappa0 94/100 --procs 16 --diag 1 --cref 0 --classes 0010 --lr 2 --epsc 0.15 --mu 2 --corr ../c94/corr_d1c0_{cls}_k94.npz --out v5_0010_k94.json > v5_0010_k94.log 2>&1
echo DONE > v5chk.done
