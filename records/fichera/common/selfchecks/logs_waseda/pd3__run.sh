#!/bin/bash
cd ~/App/lbbFichera/work/pd3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python; S=~/App/lbbFichera/code/certF/lc_cert2.py
for P in "84 2 3 4 0.15" "84 2 4 5 0.05" "83 2 4 5 0.05"; do set -- $P
/usr/bin/time -v $PY $S build --data ../d5/G2.npz --kappa0 $1/100 --procs 16 --cref 0 --classes Q0 --lr $2 --lmaxc $3 --lmax $4 --epsc $5 --mu 2 --out pd_G2_k$1_c$3_e$5.json > pd_G2_k$1_c$3_e$5.log 2>&1
done
echo DONE > pd3.done
