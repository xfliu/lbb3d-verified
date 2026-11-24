#!/bin/bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=/home/xfliu/App/lbbaudit/env/bin/python; H=/home/xfliu/App/lbbaudit/host
cd /home/xfliu/App/lbbaudit/work/gram
declare -A TY=([000]=0.012589254117941675 [100]=0.012589254117941675 [010]=0.00707945784384138 [110]=0.00707945784384138 [011]=0.00223872113856834 [111]=0.003981071705534973)
pids=""
for cl in 011 000 100 010 110 111; do
  CODE_DIR=/home/xfliu/App/lbbaudit/code EXTRA_TETS=43712,19461 /usr/bin/time -v $PY $H/check_gram_box.py ../box_B20.npz 87/100 $cl ../corr_B20_$cl.npz 8 2 2 0.15 400000 ${TY[$cl]} > check_gram_$cl.log 2>&1 &
  pids="$pids $!"
done
for p in $pids; do wait $p; done
echo DONE > gram.done
