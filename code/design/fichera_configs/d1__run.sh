#!/bin/bash
cd ~/App/lbbFichera/work/d1
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 RAYON_NUM_THREADS=4
PY=~/App/lbbFichera/env/bin/python; S=~/App/lbbFichera/code/lbbF_design.py
(/usr/bin/time -v $PY $S V1.json > V1.log 2>&1; echo DONE > V1.done) &
(/usr/bin/time -v $PY $S V2.json > V2.log 2>&1; echo DONE > V2.done) &
(/usr/bin/time -v $PY $S V3.json > V3.log 2>&1; echo DONE > V3.done) &
(/usr/bin/time -v $PY $S V4.json > V4.log 2>&1; echo DONE > V4.done) &
(/usr/bin/time -v $PY $S V5.json > V5.log 2>&1; echo DONE > V5.done) &
(/usr/bin/time -v $PY $S V6.json > V6.log 2>&1; echo DONE > V6.done) &
wait
