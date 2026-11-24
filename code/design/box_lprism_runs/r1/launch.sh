#!/bin/bash
# runs every r1 config in its own process, 6 at a time, OMP 4 threads each
cd ~/App/lbbpoly/work/r1
export PYTHONPATH=~/App/lbbpoly/work/code OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 LBB_HOST=waseda-hpc
PY=~/App/lbbpoly/env/bin/python
for f in B1_kuhn_r256_k87 B2_kuhn_r256s2_k87 B3_con16_k87 B4_kuhn_r256_k86 L1_kuhn_r128_k915 L2_kuhn_r256_k915; do
  ( /usr/bin/time -v $PY ~/App/lbbpoly/work/code/lbb3d_poly.py run $f.json > $f.log 2>&1 ) &
done
wait
echo ALLDONE > r1.done
