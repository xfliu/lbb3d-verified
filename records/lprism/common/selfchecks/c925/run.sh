#!/bin/bash
cd ~/App/lbbLcert/work/c925
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbLcert/env/bin/python; S=~/App/lbbLcert/work/v4/certL/lc_cert2.py
sha256sum ../lprism_L7.npz ~/App/lbbLcert/work/v4/certL/*.py > cert_k925.sha256
/usr/bin/time -v $PY $S run --data ../lprism_L7.npz --kappa0 37/40 --procs 24 --diag 1 --cref 1 --classes 0000,0001,0010,0011 --lr 3 --lmaxc 4 --lmax 5 --epsc 0.03 --mu 2 --corr corr_c925_{cls}.npz --out cert_k925.json > cert_k925.log 2>&1
sha256sum corr_c925_*.npz >> cert_k925.sha256
echo DONE > c925.done
