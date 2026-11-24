#!/bin/bash
cd ~/App/lbbLcert/work/c94
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbLcert/env/bin/python; S=~/App/lbbLcert/work/v4/certL/lc_cert2.py
sha256sum ../lprism_L7.npz ~/App/lbbLcert/work/v4/certL/*.py corr_d1c0_*_k94.npz > cert_k94.sha256
/usr/bin/time -v $PY $S certify --data ../lprism_L7.npz --kappa0 94/100 --procs 44 --diag 1 --cref 0 --classes 0000,0001,0010,0011 --lr 2 --epsc 0.15 --mu 2 --corr corr_d1c0_{cls}_k94.npz --out cert_k94.json > cert_k94.log 2>&1
echo DONE > c94.done
