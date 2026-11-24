#!/bin/bash
cd ~/App/lbbpoly/work/r10
export RAYON_NUM_THREADS=4 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 PYTHONPATH=~/App/lbbpoly/work/code LBB_HOST=waseda-hpc
PY=~/App/lbbpoly/env/bin/python
for f in B16_kq2 B16_kq4 B16_kq2_nt3; do
  ( /usr/bin/time -v $PY ~/App/lbbpoly/work/code/lbb3d_poly.py run $f.json > $f.log 2>&1 ) &
done
wait
echo ALLDONE > r10.done
