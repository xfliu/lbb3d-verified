#!/bin/bash
cd ~/App/lbbpoly/work/r15
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONPATH=~/App/lbbpoly/work/code LBB_HOST=waseda-hpc
PY=~/App/lbbpoly/env/bin/python
( /usr/bin/time -v $PY ~/App/lbbpoly/work/code/lbb3d_poly.py run L7_hi_001.json > L7_hi_001.log 2>&1 )
echo ALLDONE > r15.done
