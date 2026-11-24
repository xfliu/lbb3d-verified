#!/bin/bash
cd /mnt/ssd2T-2/lbb3d/trial/round2
export PYTHONPATH=/mnt/ssd2T-2/lbb3d/trial/round2/pylib
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8
PY=/usr/bin/python3
$PY lbb3d_vertex_enclosed.py run --spaces S1,S2,S3,S4 --eps 1/1000000000 --procs 24 --out enc_main.json > enc_main.log 2>&1
$PY lbb3d_vertex_enclosed.py run --spaces S1,S2,S4 --eps 1/100,1/10000 --procs 24 --out enc_eps.json > enc_eps.log 2>&1
$PY lbb3d_vertex_enclosed.py run --spaces S5 --eps 1/1000000000 --procs 24 --out enc_S5.json > enc_S5.log 2>&1
$PY lbb3d_vertex_enclosed.py run --spaces S4 --eps 1/1000000000 --N 32 --prec 256 --tol 1e-30 --procs 24 --out enc_S4_check.json > enc_S4_check.log 2>&1
echo ENC_DONE > enc.done
