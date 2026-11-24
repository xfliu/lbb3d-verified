#!/bin/bash
cd ~/App/lbbFichera/work/c90
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python; S=~/App/lbbFichera/code/certF/lc_cert2.py
cp ../o2/corr_V4_Q0_k90.npz corr_c90_Q0.npz; cp ../o2/corr_V4_S1_k90.npz corr_c90_S1.npz; cp ../d1/V4.npz fichera_V4.npz
sha256sum fichera_V4.npz ~/App/lbbFichera/code/certF/*.py corr_c90_*.npz > cert_k90.sha256
/usr/bin/time -v $PY $S certify --data fichera_V4.npz --kappa0 9/10 --procs 32 --cref 0 --classes S1,Q0 --lr 2 --lmaxc 3 --lmax 4 --epsc 0.15 --mu 2 --corr corr_c90_{cls}.npz --out cert_k90.json > cert_k90.log 2>&1
echo DONE > c90.done
