#!/bin/bash
cd ~/App/lbbLcert/work/mc
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbLcert/env/bin/python; M=~/App/lbbLcert/work/v4/certL/lc_mc.py
for sd in 21 22; do
/usr/bin/time -v $PY $M --data ../lprism_L7.npz --corr ../c94/corr_d1c0_0010_k94.npz --cls 0010 --kappa0 94/100 --diag 1 --cref 0 --npt 256 --procs 8 --mu 2 --seed $sd --out mc_0010_k94_s$sd.json > mc_0010_k94_s$sd.log 2>&1
done
echo DONE > mc2.done
