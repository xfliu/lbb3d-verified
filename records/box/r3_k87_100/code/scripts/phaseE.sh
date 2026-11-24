#!/bin/bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=/home/xfliu/App/lbbaudit/env/bin/python; H=/home/xfliu/App/lbbaudit/host; R3=/home/xfliu/App/lbbaudit/code_r3
cd /home/xfliu/App/lbbaudit/work
while [ ! -f r3/R3.done ]; do sleep 30; done
$PY $H/compare_r3.py r3/cert_r3_B20_all_87_100.json > compare_r3_mc.log 2>&1
while [ ! -f corr_sub/E2.done ]; do sleep 30; done
cd r3 && /usr/bin/time -v $PY $R3/lc_cert2.py certify --data box_B20.npz --kappa0 87/100 --procs 50 --classes 011 --lr 2 --epsc 0.15 --mu 2 --corrupt 0.01 --corr corr_B20_{cls}.npz --out E1_r3_corrupt_011.json > E1_r3_corrupt_011.log 2>&1
cd .. && echo DONE > phaseE.done
