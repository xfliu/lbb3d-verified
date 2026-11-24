#!/bin/bash
cd /mnt/ssd2T-2/lbbFichera/work/pdh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=/mnt/ssd2T-2/lbbcert/env/bin/python; S=/mnt/ssd2T-2/lbbFichera/code/certF/lc_cert2.py
D=$1; K=$2
/usr/bin/time -v $PY $S build --data ../d7/$D.npz --kappa0 $K/1000 --procs 12 --cref 0 --classes Q0 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --mu 2 --out pd_${D}_k$K.json > pd_${D}_k$K.log 2>&1
echo DONE > pd_${D}_k$K.done
