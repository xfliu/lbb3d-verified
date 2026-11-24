#!/bin/bash
cd /mnt/ssd2T-2/lbbFichera/work/d6
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 RAYON_NUM_THREADS=5
PY=/mnt/ssd2T-2/lbbcert/env/bin/python; S=/mnt/ssd2T-2/lbbFichera/code/lbbF_design.py
(/usr/bin/time -v $PY $S G3.json > G3.log 2>&1; echo DONE > G3.done) &
(/usr/bin/time -v $PY $S G4.json > G4.log 2>&1; echo DONE > G4.done) &
(/usr/bin/time -v $PY $S G5.json > G5.log 2>&1; echo DONE > G5.done) &
wait
