#!/bin/bash
cd ~/App/lbbpoly/work/r13
export RAYON_NUM_THREADS=4 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONPATH=~/App/lbbpoly/work/code LBB_HOST=waseda-hpc
PY=~/App/lbbpoly/env/bin/python
for f in L6_kq4_001 L7_fine_p3; do
  ( /usr/bin/time -v $PY ~/App/lbbpoly/work/code/lbb3d_poly.py run $f.json > $f.log 2>&1 ) &
done
wait
echo ALLDONE > r13.done
