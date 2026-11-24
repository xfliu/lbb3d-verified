#!/bin/bash
cd /mnt/ssd2T-2/lbb3d/trial
export OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=6
PY=/usr/bin/python3
for cl in 001 011 111; do
$PY lbb3d_trial.py enrich --domain cube --dlist 8,12,16,20,24 --classes $cl --which mobius,power,both --out enr_cube_$cl.json > enr_cube_$cl.log 2>&1 &
done
$PY lbb3d_trial.py enrich --domain box211 --dlist 8,12,16,20 --classes 011,111,001 --which both,mobius --out enr_box211_a.json > enr_box211_a.log 2>&1 &
$PY lbb3d_trial.py enrich --domain box211 --dlist 8,12,16,20 --classes 010,100,101,110 --which both --out enr_box211_b.json > enr_box211_b.log 2>&1 &
( $PY lbb3d_trial.py enrich --domain cube --dlist 12 --classes 011,111 --which both --sigma 0.25 --K 92 --p 22 --out enr_cube_quadB.json > enr_cube_quadB.log 2>&1 ;
  $PY lbb3d_trial.py enrich --domain cube --dlist 12 --classes 011,111 --which both --sigma 0.15 --K 40 --p 26 --out enr_cube_quadC.json > enr_cube_quadC.log 2>&1 ) &
( $PY lbb3d_trial.py ref2d --rect 1,1 --dlist 8,16,24 --classes 11,10,00 --which mobius,both --out ref2d_square.json > ref2d_square.log 2>&1 ;
  $PY lbb3d_trial.py ref2d --rect 1,0.5 --dlist 8,16,24 --classes 11,10,01,00 --which both --out ref2d_rect.json > ref2d_rect.log 2>&1 ;
  $PY lbb3d_trial.py fdcheck --out fdcheck.json > fdcheck.log 2>&1 ) &
wait
echo ALL_ENR_DONE > enr_all.done
