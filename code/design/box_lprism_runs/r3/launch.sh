#!/bin/bash
cd ~/App/lbbpoly/work/r3
export RAYON_NUM_THREADS=4 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 PYTHONPATH=~/App/lbbpoly/work/code LBB_HOST=waseda-hpc
PY=~/App/lbbpoly/env/bin/python
for f in B10_k86_cap02_loss20_p4 B11_k86_cap05_loss20_p4 B12_k86_cap02_loss100_p4 B13_k86_cap02_loss20_p4_th6 B14_k87_cap05_loss20_p4 B15_k86_cap02_loss20_p5; do
  ( /usr/bin/time -v $PY ~/App/lbbpoly/work/code/lbb3d_poly.py run $f.json > $f.log 2>&1 ) &
done
wait
echo ALLDONE > r3.done
