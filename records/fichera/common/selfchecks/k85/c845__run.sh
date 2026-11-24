#!/bin/bash
cd ~/App/lbbFichera/work/c845
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python; S=~/App/lbbFichera/code/certF/lc_cert2.py
cp ../o7/corr_G2_Q0_k845_lr2.npz corr_c845_Q0.npz; cp ../o7/corr_G2_S1_k845_lr2.npz corr_c845_S1.npz; cp ../d5/G2.npz fichera_G2.npz
sha256sum fichera_G2.npz ~/App/lbbFichera/code/certF/*.py corr_c845_*.npz > cert_k845.sha256
/usr/bin/time -v $PY $S certify --data fichera_G2.npz --kappa0 169/200 --procs 32 --cref 0 --classes Q0,S1 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --mu 2 --corr corr_c845_{cls}.npz --out cert_k845.json > cert_k845.log 2>&1
echo DONE > c845.done
