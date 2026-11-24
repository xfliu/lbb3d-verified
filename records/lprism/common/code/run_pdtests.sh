#!/bin/bash
cd ~/App/lbbLcert/work/st
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbLcert/env/bin/python; S=~/App/lbbLcert/work/v4/certL/lc_cert2.py
C="--data ../lprism_L7.npz --diag 1 --mu 2 --cref 0 --lr 2 --lmaxc 2 --lmax 2 --epsc 0.15 --procs 8"
/usr/bin/time -v $PY $S build $C --pdtest 1 --kappa0 89/100 --out pd_k89.json > pd_k89.log 2>&1
/usr/bin/time -v $PY $S build $C --pdtest 1 --kappa0 2237/2500 --out pd_k8948.json > pd_k8948.log 2>&1
echo DONE > st2.done
