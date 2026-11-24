#!/bin/bash
cd /mnt/ssd2T-2/lbb3d/trial
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8
PY=/usr/bin/python3
( $PY lbb3d_trial.py vertex --cone half --Mlist 4,8,12,16 --sigma 0.15 --K 12 --p 16 --rtol 1e-10 --out final_vtx_half.json > final_vtx_half.log 2>&1
  $PY lbb3d_trial.py vertex --cone lune --Mlist 4,8,12,16,20,24 --sigma 0.15 --K 12 --p 16 --rtol 1e-10 --out final_vtx_lune.json > final_vtx_lune.log 2>&1
  $PY lbb3d_trial.py vertex --cone octant --Mlist 2,4,8,12,16,20,24,30 --sigma 0.15 --K 12 --p 16 --rtol 1e-10,1e-12 --out final_vtx_octant_reg.json > final_vtx_octant_reg.log 2>&1
  $PY lbb3d_trial.py vertex --cone octant --Mlist 8,16 --sigma 0.15 --K 20 --p 22 --rtol 1e-10 --out final_vtx_octant_regB.json > final_vtx_octant_regB.log 2>&1
  $PY lbb3d_trial.py cubevertex --Mlist 8,16 --epslist 0.2,0.1,0.05,0.02,0.01 --sigma 0.15 --K 12 --p 16 --rtol 1e-10 --out final_cubevtx_reg.json > final_cubevtx_reg.log 2>&1 ) &
( $PY lbb3d_trial.py vertex --cone octant --Mlist 8,16,24 --alphas "0.3:0.4:0.5:0.6:0.7:0.8;0.2:0.3:0.4:0.5:0.6:0.7:0.8:0.9:1.2:1.4:1.6:1.8" --sigma 0.15 --K 36 --p 10 --rtol 1e-10,1e-12 --out final_vtx_octant_sing.json > final_vtx_octant_sing.log 2>&1
  $PY lbb3d_trial.py vertex --cone octant --Mlist 16 --alphas "0.3:0.4:0.5:0.6:0.7:0.8" --sigma 0.25 --K 50 --p 12 --rtol 1e-10 --out final_vtx_octant_singB.json > final_vtx_octant_singB.log 2>&1 ) &
( $PY lbb3d_trial.py cubevertex --Mlist 16 --epslist 0.2,0.1,0.05,0.02,0.01 --alphas "0.3:0.4:0.5:0.6:0.7:0.8" --sigma 0.15 --K 36 --p 10 --rtol 1e-10 --out final_cubevtx_sing.json > final_cubevtx_sing.log 2>&1 ) &
wait
echo FINAL_VTX_DONE > final_vtx.done
