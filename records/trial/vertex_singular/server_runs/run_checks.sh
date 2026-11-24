#!/bin/bash
cd /mnt/ssd2T-2/lbb3d/trial/round2
export PYTHONPATH=/mnt/ssd2T-2/lbb3d/trial/round2/pylib
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
while [ ! -f final_enc_main.json ] || ! grep -q DONE_MARKER final_enc_main.log; do sleep 10; done
/usr/bin/python3 checks_r2.py final_enc_main.json > checks_r2.log 2>&1
echo CHECKS_DONE > checks.done
