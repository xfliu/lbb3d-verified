#!/bin/bash
cd /mnt/ssd2T-2/lbbFichera/work/d7
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 RAYON_NUM_THREADS=8
PY=/mnt/ssd2T-2/lbbcert/env/bin/python; S=/mnt/ssd2T-2/lbbFichera/code/lbbF_design.py
(/usr/bin/time -v $PY $S G6.json > G6.log 2>&1; echo DONE > G6.done) &
(/usr/bin/time -v $PY $S G7.json > G7.log 2>&1; echo DONE > G7.done) &
wait
