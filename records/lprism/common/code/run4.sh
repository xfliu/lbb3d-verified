#!/bin/bash
cd ~/App/lbbLcert/work/mc
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbLcert/env/bin/python; M=~/App/lbbLcert/work/v4/certL/lc_mc.py
$PY $M --data ../lprism_L7.npz --corr ../c93/corr_c93_0010.npz --cls 0010 --kappa0 93/100 --diag 1 --cref 1 --npt 32 --procs 8 --mu 2 --seed 32 --out mc_0010_k93_s32.json > mc_0010_k93_s32.log 2>&1 &
P1=$!
$PY $M --data ../lprism_L7.npz --corr ../c925/corr_c925_0010.npz --cls 0010 --kappa0 37/40 --diag 1 --cref 1 --npt 32 --procs 8 --mu 2 --seed 41 --out mc_0010_k925_s41.json > mc_0010_k925_s41.log 2>&1 &
P2=$!
$PY $M --data ../lprism_L7.npz --corr ../c925/corr_c925_0010.npz --cls 0010 --kappa0 37/40 --diag 1 --cref 1 --npt 32 --procs 8 --mu 2 --seed 42 --out mc_0010_k925_s42.json > mc_0010_k925_s42.log 2>&1 &
P3=$!
wait $P1; wait $P2; wait $P3; echo DONE > mc4.done
