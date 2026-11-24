#!/bin/bash
cd /mnt/ssd2T-2/lbbFichera/work/d5
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 RAYON_NUM_THREADS=6
PY=/mnt/ssd2T-2/lbbcert/env/bin/python; S=/mnt/ssd2T-2/lbbFichera/code/lbbF_design.py
(/usr/bin/time -v $PY $S G1.json > G1.log 2>&1; echo DONE > G1.done) &
(/usr/bin/time -v $PY $S G2.json > G2.log 2>&1; echo DONE > G2.done) &
wait
