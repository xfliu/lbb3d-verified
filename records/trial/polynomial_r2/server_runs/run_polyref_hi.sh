#!/bin/bash
cd /mnt/ssd2T-2/lbb3d/trial
export OMP_NUM_THREADS=12 OPENBLAS_NUM_THREADS=12
PY=/usr/bin/python3
while [ ! -f polyref.done ]; do sleep 10; done
$PY lbb3d_trial.py poly --domain cube --classes 011 --dlist 44,48 --exact 44,48 --out polyref_cube_hi.json > polyref_cube_hi.log 2>&1
echo POLYREF_HI_DONE > polyref_hi.done
