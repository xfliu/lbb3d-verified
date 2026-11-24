#!/bin/bash
cd /mnt/ssd2T-2/lbb3d/trial
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8
PY=/usr/bin/python3
$PY lbb3d_trial.py dims --dmax 30 --exact-upto 8 --out dims.json > dims.log 2>&1 &
$PY lbb3d_trial.py poly --domain cube --dlist 1-30 --exact 4,8,12,16,20,24,28,30 --out poly_cube.json > poly_cube.log 2>&1 &
$PY lbb3d_trial.py poly --domain box211 --dlist 1-30 --exact 4,8,12,16,20,24,28,30 --out poly_box211.json > poly_box211.log 2>&1 &
$PY lbb3d_trial.py poly --domain lprism --dlist 1-18 --exact 4,8,12,14,16,18 --out poly_lprism.json > poly_lprism.log 2>&1 &
$PY lbb3d_trial.py poly --domain fichera --dlist 1-14 --exact 4,8,10,12,14 --out poly_fichera.json > poly_fichera.log 2>&1 &
wait
echo ALL_POLY_DONE > poly_all.done
