#!/bin/bash
cd ~/App/lbbFichera/work/pd1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python; S=~/App/lbbFichera/code/certF/lc_cert2.py
for K in 87 86; do for P in "2 4 5 0.05" "3 4 5 0.03"; do set -- $P
/usr/bin/time -v $PY $S build --data ../d1/V4.npz --kappa0 $K/100 --procs 16 --cref 0 --classes Q0 --lr $1 --lmaxc $2 --lmax $3 --epsc $4 --mu 2 --out pd_V4_k${K}_lr$1_c$2_e$4.json > pd_V4_k${K}_lr$1_c$2_e$4.log 2>&1
done; done
echo DONE > pd1.done
