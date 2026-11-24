#!/bin/bash
cd ~/App/lbbLcert/work/pdl
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbLcert/env/bin/python; S=~/App/lbbLcert/work/v5/certL/lc_cert2.py
for K in 4567/5000 229/250 23/25; do T=${K/\//_}
/usr/bin/time -v $PY $S build --pdtest 1 --data ../lprism_L7.npz --kappa0 $K --procs 8 --diag 1 --cref 1 --lr 3 --lmaxc 4 --lmax 5 --epsc 0.03 --mu 2 --out pd_$T.json > pd_$T.log 2>&1
done
echo DONE > pdl.done
