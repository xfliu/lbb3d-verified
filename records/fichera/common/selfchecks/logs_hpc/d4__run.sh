#!/bin/bash
cd /mnt/ssd2T-2/lbbFichera/work/d4
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 RAYON_NUM_THREADS=4
PY=/mnt/ssd2T-2/lbbcert/env/bin/python; S=/mnt/ssd2T-2/lbbFichera/code/lbbF_design.py
(/usr/bin/time -v $PY $S F1.json > F1.log 2>&1; echo DONE > F1.done) &
(/usr/bin/time -v $PY $S F2.json > F2.log 2>&1; echo DONE > F2.done) &
(/usr/bin/time -v $PY $S F3.json > F3.log 2>&1; echo DONE > F3.done) &
(/usr/bin/time -v $PY $S F4.json > F4.log 2>&1; echo DONE > F4.done) &
wait
