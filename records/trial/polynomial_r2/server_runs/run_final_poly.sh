#!/bin/bash
cd /mnt/ssd2T-2/lbb3d/trial
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8
PY=/usr/bin/python3
$PY lbb3d_trial.py poly --domain cube --dlist 1-36 --exact 4,8,12,16,20,24,28,30,32,34,36 --out final_poly_cube.json > final_poly_cube.log 2>&1 &
$PY lbb3d_trial.py poly --domain box211 --dlist 1-36 --exact 4,8,12,16,20,24,28,30,32,34,36 --out final_poly_box211.json > final_poly_box211.log 2>&1 &
$PY lbb3d_trial.py poly --domain lprism --dlist 1-24 --exact 4,8,12,16,20,22,24 --out final_poly_lprism.json > final_poly_lprism.log 2>&1 &
$PY lbb3d_trial.py poly --domain fichera --dlist 1-20 --exact 4,8,12,16,18,20 --out final_poly_fichera.json > final_poly_fichera.log 2>&1 &
wait
for f in final_poly_cube final_poly_box211 final_poly_lprism final_poly_fichera polyref_cube polyref_box211 polyref_cube_hi; do
  $PY lbb3d_trial.py verify --cert ${f}_certs.json --out verify_${f}.json > verify_${f}.log 2>&1
done
echo FINAL_POLY_DONE > final_poly.done
