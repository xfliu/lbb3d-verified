#!/bin/bash
# Phase B: corrupted correctors (independent noise of relative size 1e-2 on every free nodal value), all six classes, kappa0 = 87/100,
# exactly the certificate command plus --corrupt 0.01 (copies of the six corrector files of the certificate run).
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=/home/xfliu/App/lbbaudit/env/bin/python; ORIG=/home/xfliu/App/lbbaudit/code
cd /home/xfliu/App/lbbaudit/work
sha256sum corr_B20_*.npz > corr_copies.sha256
/usr/bin/time -v $PY $ORIG/lc_cert2.py certify --data box_B20.npz --kappa0 87/100 --procs 32 --classes 000,100,010,110,011,111 --lr 2 --epsc 0.15 --mu 2 --corrupt 0.01 --corr corr_B20_{cls}.npz --out B_corrupt.json > B_corrupt.log 2>&1
echo DONE > phaseB.done
