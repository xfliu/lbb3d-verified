#!/bin/bash
cd /mnt/ssd2T-2/lbbFichera/work/d3
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 RAYON_NUM_THREADS=4
PY=/mnt/ssd2T-2/lbbcert/env/bin/python; S=/mnt/ssd2T-2/lbbFichera/code/lbbF_design.py
(/usr/bin/time -v $PY $S E1.json > E1.log 2>&1; echo DONE > E1.done) &
(/usr/bin/time -v $PY $S E2.json > E2.log 2>&1; echo DONE > E2.done) &
(/usr/bin/time -v $PY $S E3.json > E3.log 2>&1; echo DONE > E3.done) &
wait
