#!/bin/bash
cd ~/App/lbbpoly/work/r9
export RAYON_NUM_THREADS=4 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 PYTHONPATH=~/App/lbbpoly/work/code LBB_HOST=waseda-hpc
PY=~/App/lbbpoly/env/bin/python
( /usr/bin/time -v $PY ~/App/lbbpoly/work/code/lbb3d_poly.py run B20_fine_r512_h32.json > B20_fine_r512_h32.log 2>&1 )
echo ALLDONE > r9.done
