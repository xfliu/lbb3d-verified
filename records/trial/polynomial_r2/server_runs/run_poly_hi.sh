#!/bin/bash
cd /mnt/ssd2T-2/lbb3d/trial
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8
PY=/usr/bin/python3
$PY lbb3d_trial.py poly --domain cube --dlist 31-36 --exact 32,34,36 --out poly_cube_hi.json > poly_cube_hi.log 2>&1 &
$PY lbb3d_trial.py poly --domain box211 --dlist 31-36 --exact 32,34,36 --out poly_box211_hi.json > poly_box211_hi.log 2>&1 &
$PY lbb3d_trial.py poly --domain lprism --dlist 19-24 --exact 20,22,24 --out poly_lprism_hi.json > poly_lprism_hi.log 2>&1 &
$PY lbb3d_trial.py poly --domain fichera --dlist 15-20 --exact 16,18,20 --out poly_fichera_hi.json > poly_fichera_hi.log 2>&1 &
wait
echo ALL_POLY_HI_DONE > poly_hi.done
