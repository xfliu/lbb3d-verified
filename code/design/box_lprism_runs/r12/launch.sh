#!/bin/bash
cd ~/App/lbbpoly/work/r12
export RAYON_NUM_THREADS=4 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 PYTHONPATH=~/App/lbbpoly/work/code LBB_HOST=waseda-hpc
PY=~/App/lbbpoly/env/bin/python
for f in B20_all_hc64 B20_kq2 B20_hc64_q3; do
  ( /usr/bin/time -v $PY ~/App/lbbpoly/work/code/lbb3d_poly.py run $f.json > $f.log 2>&1 ) &
done
wait
echo ALLDONE > r12.done
