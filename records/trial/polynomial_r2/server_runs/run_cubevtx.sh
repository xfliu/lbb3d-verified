#!/bin/bash
cd /mnt/ssd2T-2/lbb3d/trial
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8
PY=/usr/bin/python3
while [ ! -f vtx.done ]; do sleep 20; done
$PY lbb3d_trial_v2.py cubevertex --Mlist 8,16 --epslist 0.2,0.1,0.05,0.02,0.01 --sigma 0.15 --K 12 --p 16 --rtol 1e-10 --out cubevtx_reg.json > cubevtx_reg.log 2>&1
$PY lbb3d_trial_v2.py cubevertex --Mlist 16 --epslist 0.2,0.1,0.05,0.02,0.01 --alphas "0.3:0.4:0.5:0.6:0.7:0.8" --sigma 0.15 --K 36 --p 10 --rtol 1e-10 --out cubevtx_sing.json > cubevtx_sing.log 2>&1
echo CUBEVTX_DONE > cubevtx.done
