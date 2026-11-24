#!/bin/bash
# Phase C (after phase A): PD-floor builds 0.8698 / 0.8695 (32 procs), then independent MC (24 procs) + check_gram, 6 classes (1 proc each)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=/home/xfliu/App/lbbaudit/env/bin/python; ORIG=/home/xfliu/App/lbbaudit/code; H=/home/xfliu/App/lbbaudit/host
cd /home/xfliu/App/lbbaudit/work
while [ ! -f phaseA.done ]; do sleep 20; done
OPT="--lr 2 --epsc 0.15 --mu 2"; T="/usr/bin/time -v"
$T $PY $ORIG/lc_cert2.py build --data box_B20.npz --kappa0 8698/10000 --procs 32 $OPT --out A12_build_8698.json > A12_build_8698.log 2>&1
$T $PY $ORIG/lc_cert2.py build --data box_B20.npz --kappa0 8695/10000 --procs 32 $OPT --out A13_build_8695.json > A13_build_8695.log 2>&1
mkdir -p gram && cd gram
declare -A TY=([000]=0.012589254117941675 [100]=0.012589254117941675 [010]=0.00707945784384138 [110]=0.00707945784384138 [011]=0.00223872113856834 [111]=0.003981071705534973)
pids=""
for cl in 011 000 100 010 110 111; do
  EXTRA_TETS=43712,19461 $T $PY $H/check_gram_box.py ../box_B20.npz 87/100 $cl ../corr_B20_$cl.npz 8 2 2 0.15 400000 ${TY[$cl]} > check_gram_$cl.log 2>&1 &
  pids="$pids $!"
done
cd .. && mkdir -p mc && cd mc
$T $PY $H/indep_mc.py ../box_B20.npz 87/100 011 ../corr_B20_011.npz 100000000 8 2 24 ../cert_B20_all_87_100_G011.npz ${TY[011]} 8 $ORIG > indep_mc_011.log 2>&1
for cl in 000 100 010 110 111; do
  $T $PY $H/indep_mc.py ../box_B20.npz 87/100 $cl ../corr_B20_$cl.npz 20000000 4 2 24 ../cert_B20_all_87_100_G$cl.npz ${TY[$cl]} 4 $ORIG > indep_mc_$cl.log 2>&1
done
for p in $pids; do wait $p; done
cd .. && echo DONE > phaseC.done
