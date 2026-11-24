#!/bin/bash
# self-checks of lc_cert2.py (run after the certificate run; uses its corrector files)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=/mnt/ssd2T-2/lbb2d_poly/env/bin/python
cd /mnt/ssd2T-2/lbbcert/r5/w2
K0=${K0:-39/50}; KLOW=${KLOW:-77/100}
OPT="--lr 2 --epsc 0.15 --mu 2"
# S1: refusal at/below the enclosed lower bound kappa >= 0.767204561906 (no computation may certify there)
$PY lc_cert2.py certify --data rec.npz --kappa0 767204561906/1000000000000 --procs 4 $OPT --classes 110 --corr corrM2_{cls}.npz --out sc1_refuse_lower.json > sc1_refuse_lower.log 2>&1
$PY lc_cert2.py certify --data rec.npz --kappa0 76/100 --procs 4 $OPT --classes 110 --corr corrM2_{cls}.npz --out sc1b_refuse_lower.json > sc1b_refuse_lower.log 2>&1
# S2: refusal where C'' is not positive definite (above the enclosed lower bound, below the PD limit 0.76801 of the multiplier data)
$PY lc_cert2.py certify --data rec.npz --kappa0 7675/10000 --procs 30 $OPT --classes 110 --corr corrM2_{cls}.npz --out sc2_refuse_pd.json > sc2_refuse_pd.log 2>&1
# S5: Gram entries against an independent quadrature (8 interior + 4 near-edge tets, Monte Carlo 400k points per tet)
$PY check_gram.py rec.npz $K0 110 corrM2_110.npz 8 2 2 0.15 400000 ${TY:-0.0224} > sc5_check_gram.log 2>&1 &
p5=$!
# S3: just below: class 110 at KLOW with the same correctors (any corrector is admissible)
$PY lc_cert2.py certify --data rec.npz --kappa0 $KLOW --procs 14 $OPT --classes 110 --corr corrM2_{cls}.npz --out sc3_below.json > sc3_below.log 2>&1 &
p3=$!
# S4: deliberately corrupted correctors (noise of relative size 1e-2 on every free nodal value), class 110 at the certified kappa0
$PY lc_cert2.py certify --data rec.npz --kappa0 $K0 --procs 14 $OPT --classes 110 --corrupt 0.01 --corr corrM2_{cls}.npz --out sc4_corrupt.json > sc4_corrupt.log 2>&1 &
p4=$!
wait $p3; wait $p4; wait $p5
echo SELFCHECK_DONE > selfcheck.done
