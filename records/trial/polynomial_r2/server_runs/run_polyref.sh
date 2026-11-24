#!/bin/bash
cd /mnt/ssd2T-2/lbb3d/trial
export OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10
PY=/usr/bin/python3
$PY lbb3d_trial.py poly --domain cube --classes 011 --dlist 30,32,34,36,38,40 --exact 30,32,34,36,38,40 --out polyref_cube.json > polyref_cube.log 2>&1 &
$PY lbb3d_trial.py poly --domain box211 --classes 011 --dlist 30,32,34,36,38,40 --exact 30,32,34,36,38,40 --out polyref_box211.json > polyref_box211.log 2>&1 &
wait
echo POLYREF_DONE > polyref.done
