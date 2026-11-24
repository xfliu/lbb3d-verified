#!/bin/bash
cd ~/App/lbbFichera/work/pd2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python; S=~/App/lbbFichera/code/certF/lc_cert2.py
for K in 85 84; do
/usr/bin/time -v $PY $S build --data ../d4/F2.npz --kappa0 $K/100 --procs 8 --cref 0 --classes Q0 --lr 2 --lmaxc 3 --lmax 4 --epsc 0.15 --mu 2 --out pd_F2_k$K.json > pd_F2_k$K.log 2>&1
done
echo DONE > pd2.done
