#!/bin/bash
cd /mnt/ssd2T-2/lbb3d/trial
export OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=6
PY=/usr/bin/python3
$PY lbb3d_trial.py enrich --domain box211 --dlist 16,20 --classes 011,111,001 --which both --out enr_box211_c.json > enr_box211_c.log 2>&1 &
$PY lbb3d_trial.py enrich --domain cube --dlist 20,24 --classes 111 --which both --out enr_cube_111_hi.json > enr_cube_111_hi.log 2>&1 &
wait
echo ENR2_DONE > enr2.done
