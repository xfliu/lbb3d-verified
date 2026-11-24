#!/bin/sh
cd /mnt/ssd2T-2/lbb3d/ess
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
/usr/bin/time -v venv/bin/python lbb3d_ess_enclosure.py --spaces S6 --check_eps 1/1000000000000,1/1000000 --procs 4 --out res_S6.json > run_S6.log 2>&1
/usr/bin/time -v venv/bin/python lbb3d_ess_enclosure.py --spaces S8,S9,S7,S10 --procs 4 --out res_more.json > run_more.log 2>&1
echo ALLDONE > done.flag
