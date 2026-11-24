#!/bin/bash
cd ~/App/lbbFichera/work/c87
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python; S=~/App/lbbFichera/code/certF/lc_cert2.py
cp ../o4/corr_V4_Q0_k87_cr0.npz corr_c87_Q0.npz; cp ../o4/corr_V4_S1_k87_cr0.npz corr_c87_S1.npz; cp ../d1/V4.npz fichera_V4.npz
sha256sum fichera_V4.npz ~/App/lbbFichera/code/certF/*.py corr_c87_*.npz > cert_k87.sha256
/usr/bin/time -v $PY $S certify --data fichera_V4.npz --kappa0 87/100 --procs 32 --cref 0 --classes S1,Q0 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --mu 2 --corr corr_c87_{cls}.npz --out cert_k87.json > cert_k87.log 2>&1
echo DONE > c87.done
