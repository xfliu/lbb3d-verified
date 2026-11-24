#!/bin/bash
cd ~/App/lbbFichera/work/c85
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python; S=~/App/lbbFichera/code/certF/lc_cert2.py
cp ../o6/corr_G2_Q0_k85_100_c4.npz corr_c85_Q0.npz; cp ../o6/corr_G2_S1_k85_100_c4.npz corr_c85_S1.npz; cp ../d5/G2.npz fichera_G2.npz
sha256sum fichera_G2.npz ~/App/lbbFichera/code/certF/*.py corr_c85_*.npz > cert_k85.sha256
/usr/bin/time -v $PY $S certify --data fichera_G2.npz --kappa0 17/20 --procs 32 --cref 0 --classes S1,Q0 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --mu 2 --corr corr_c85_{cls}.npz --out cert_k85.json > cert_k85.log 2>&1
echo DONE > c85.done
