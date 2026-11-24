#!/bin/bash
cd /mnt/ssd2T-2/lbbFichera/work/d2
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 RAYON_NUM_THREADS=4
PY=/mnt/ssd2T-2/lbbcert/env/bin/python; S=/mnt/ssd2T-2/lbbFichera/code/lbbF_design.py
(/usr/bin/time -v $PY $S D1.json > D1.log 2>&1; echo DONE > D1.done) &
(/usr/bin/time -v $PY $S D2.json > D2.log 2>&1; echo DONE > D2.done) &
(/usr/bin/time -v $PY $S D4.json > D4.log 2>&1; echo DONE > D4.done) &
(/usr/bin/time -v $PY $S D5.json > D5.log 2>&1; echo DONE > D5.done) &
wait
