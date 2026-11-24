#!/bin/bash
cd ~/App/lbbpoly/work/r2
export RAYON_NUM_THREADS=4 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 PYTHONPATH=~/App/lbbpoly/work/code LBB_HOST=waseda-hpc
PY=~/App/lbbpoly/env/bin/python
for f in B7_B1design_point B5_k86_cap02_loss20_p4 B6_k86_cap02_loss20_p3 B8_k86_cap02_loss100_p4 B9_k86_cap01_loss20_p4_th6; do
  ( /usr/bin/time -v $PY ~/App/lbbpoly/work/code/lbb3d_poly.py run $f.json > $f.log 2>&1 ) &
done
wait
echo ALLDONE > r2.done
