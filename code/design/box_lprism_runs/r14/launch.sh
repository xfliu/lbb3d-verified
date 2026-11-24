#!/bin/bash
cd ~/App/lbbpoly/work/r14
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 PYTHONPATH=~/App/lbbpoly/work/code LBB_HOST=waseda-hpc
PY=~/App/lbbpoly/env/bin/python
( /usr/bin/time -v $PY ~/App/lbbpoly/work/code/lbb3d_poly.py run L6_kq2_hi.json > L6_kq2_hi.log 2>&1 ) &
( OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 /usr/bin/time -v $PY ~/App/lbbpoly/work/code/lbb3d_poly.py run L6_kq4_001_hi.json > L6_kq4_001_hi.log 2>&1 ) &
wait
echo ALLDONE > r14.done
