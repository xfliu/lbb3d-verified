#!/bin/bash
cd /mnt/ssd2T-2/lbb3d/vertex
PY=./venv/bin/python
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
$PY lbb3d_vertex.py cache > cache.log 2>&1
(OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 $PY lbb3d_vertex.py jobs --jobs jobs_trefftz.json --out rows_trefftz.jsonl --procs 1 > trefftz.log 2>&1 &)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
($PY lbb3d_vertex.py jobs --jobs jobs_fe.json --out rows_fe.jsonl --procs 4 > fe.log 2>&1 &)
$PY lbb3d_vertex.py jobs --jobs jobs_mult.json --out rows_mult.jsonl --procs 6 > mult.log 2>&1
$PY lbb3d_vertex.py jobs --jobs jobs_big.json --out rows_mult.jsonl --procs 2 > big.log 2>&1
echo LAUNCH_DONE
