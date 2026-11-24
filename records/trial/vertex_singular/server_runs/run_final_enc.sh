#!/bin/bash
cd /mnt/ssd2T-2/lbb3d/trial/round2
export PYTHONPATH=/mnt/ssd2T-2/lbb3d/trial/round2/pylib
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8
PY=/usr/bin/python3
$PY -m pip install --no-warn-script-location --target /mnt/ssd2T-2/lbb3d/trial/round2/pylib sympy > pip_sympy.log 2>&1
( OMP_NUM_THREADS=2 $PY symcheck.py S1 S2 S3 S4 S5 S6 S7 > symcheck.log 2>&1 ) &
$PY lbb3d_vertex_enclosed.py run --spaces S1,S2,S3,S4,S5,S6,S7 --eps 1/1000000000 --procs 24 --out final_enc_main.json > final_enc_main.log 2>&1
$PY lbb3d_vertex_enclosed.py run --spaces S1,S2,S4 --eps 1/100,1/10000 --procs 24 --out final_enc_eps.json > final_enc_eps.log 2>&1
$PY lbb3d_vertex_enclosed.py run --spaces S5,S6,S7 --eps 1/1000000000000 --procs 24 --out final_enc_eps12.json > final_enc_eps12.log 2>&1
$PY lbb3d_vertex_enclosed.py run --spaces S4 --eps 1/1000000000 --N 32 --prec 256 --tol 1e-30 --procs 24 --out final_enc_S4_check.json > final_enc_S4_check.log 2>&1
wait
echo FINAL_ENC_DONE > final_enc.done
