#!/bin/bash
cd ~/App/lbbpoly/work/r8
export RAYON_NUM_THREADS=4 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONPATH=~/App/lbbpoly/work/code LBB_HOST=waseda-hpc
PY=~/App/lbbpoly/env/bin/python
( /usr/bin/time -v $PY ~/App/lbbpoly/work/code/lbb3d_poly.py run B16_graded1024_hmax96.json > B16_graded1024_hmax96.log 2>&1 )
echo ALLDONE > r8.done
