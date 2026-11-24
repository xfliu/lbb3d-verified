#!/bin/bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=/mnt/ssd2T-2/lbb2d_poly/env/bin/python
/usr/bin/time -v $PY check_global.py rec.npz 39/50 110 corrM2_110.npz 30000000 16 2 29 cert_k78_G110.npz > sc6_check_global.log 2>&1
