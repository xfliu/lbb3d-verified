#!/bin/bash
cd ~/App/lbbLcert/work/mc
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbLcert/env/bin/python; M=~/App/lbbLcert/work/v4/certL/lc_mc.py
/usr/bin/time -v $PY $M --data ../lprism_L7.npz --corr ../c93/corr_c93_0010.npz --cls 0010 --kappa0 93/100 --diag 1 --cref 1 --npt 32 --procs 8 --mu 2 --seed 31 --out mc_0010_k93_s31.json > mc_0010_k93_s31.log 2>&1
echo DONE > mc3.done
