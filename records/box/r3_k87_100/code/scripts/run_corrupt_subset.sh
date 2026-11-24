#!/bin/bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=/home/xfliu/App/lbbaudit/env/bin/python; H=/home/xfliu/App/lbbaudit/host
mkdir -p /home/xfliu/App/lbbaudit/work/corr_sub && cd /home/xfliu/App/lbbaudit/work/corr_sub
ln -sf ../box_B20.npz box_B20.npz; for c in 000 100 010 110 011 111; do ln -sf ../corr_B20_$c.npz corr_B20_$c.npz; done
CODE_DIR=/home/xfliu/App/lbbaudit/code_r3 SUBSET_STRIDE=10 /usr/bin/time -v $PY $H/wrap_subset.py certify --data box_B20.npz --kappa0 87/100 --procs 12 --classes 000,100,010,110,011,111 --lr 2 --epsc 0.15 --mu 2 --corrupt 0.01 --corr corr_B20_{cls}.npz --out E2_corrupt_sub10.json > E2_corrupt_sub10.log 2>&1
echo DONE > E2.done
