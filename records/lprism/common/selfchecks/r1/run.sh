#!/bin/bash
cd ~/App/lbbLcert/work/r1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbLcert/env/bin/python; S=~/App/lbbLcert/work/certL/lc_cert2.py
/usr/bin/time -v $PY $S oracle --data ../lprism_L7.npz --kappa0 94/100 --procs 48 --diag 1 --classes 0010,0011,0000,0001 --lr 2 --epsc 0.15 --mu 2 --corr corr_d1_{cls}_k94.npz --out or_d1_k94.json > or_d1_k94.log 2>&1 &
P1=$!
/usr/bin/time -v $PY $S oracle --data ../lprism_L7.npz --kappa0 94/100 --procs 40 --diag 0 --classes 001 --lr 2 --epsc 0.15 --mu 2 --corr corr_d0_{cls}_k94.npz --out or_d0_k94.json > or_d0_k94.log 2>&1 &
P2=$!
wait $P1; wait $P2; echo DONE > r1.done
