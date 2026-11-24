#!/bin/bash
# certified run (hpc, /mnt/ssd2T-2/lbbcert/r5/w2): oracle for missing correctors, then the verifier for all four classes
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=/mnt/ssd2T-2/lbb2d_poly/env/bin/python
/usr/bin/time -v $PY lc_cert2.py run --data rec.npz --kappa0 39/50 --procs 30 --classes 000,100,110,111 --lr 2 --epsc 0.15 --mu 2 --corr corrM2_{cls}.npz --out cert_k78.json > cert_k78.log 2>&1
# verification only (no oracle; uses the stored corrector files):
#   $PY lc_cert2.py certify --data rec.npz --kappa0 39/50 --procs 30 --classes 000,100,110,111 --lr 2 --epsc 0.15 --mu 2 --corr corrM2_{cls}.npz --out cert.json
