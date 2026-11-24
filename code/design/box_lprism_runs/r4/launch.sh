#!/bin/bash
cd ~/App/lbbpoly/work/r4
export RAYON_NUM_THREADS=4 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 PYTHONPATH=~/App/lbbpoly/work/code LBB_HOST=waseda-hpc
PY=~/App/lbbpoly/env/bin/python
for f in B12_hc16 B12_q3 B16_prune05 B17_prune05_hc64 B18_prune10; do
  ( /usr/bin/time -v $PY ~/App/lbbpoly/work/code/lbb3d_poly.py run $f.json > $f.log 2>&1 ) &
done
wait
echo ALLDONE > r4.done
