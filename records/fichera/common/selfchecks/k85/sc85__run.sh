#!/bin/bash
# self-checks for kappa0 = 17/20 (data G2): Monte Carlo of the binding class Q0 with the certificate corrector; corrupted correctors (coarse-piece configuration, same data)
cd ~/App/lbbFichera/work/sc85
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python; S=~/App/lbbFichera/code/certF/lc_cert2.py; M=~/App/lbbFichera/code/certF/lc_mc.py
sha256sum ../c85/fichera_G2.npz ../c85/corr_c85_Q0.npz ../o5/corr_G2_Q0_k85_c3.npz ../o5/corr_G2_S1_k85_c3.npz ~/App/lbbFichera/code/certF/*.py > sc85_inputs.sha256
(for SEED in 11 12; do /usr/bin/time -v $PY $M --data ../c85/fichera_G2.npz --corr ../c85/corr_c85_Q0.npz --cls Q0 --kappa0 17/20 --cref 0 --npt 32 --procs 8 --mu 2 --seed $SEED --out mc_k85_Q0_s$SEED.json > mc_k85_Q0_s$SEED.log 2>&1; done; echo DONE > mc.done) &
/usr/bin/time -v $PY $S certify --data ../c85/fichera_G2.npz --kappa0 17/20 --procs 24 --cref 0 --classes S1,Q0 --lr 2 --lmaxc 3 --lmax 4 --epsc 0.15 --mu 2 --corrupt 0.01 --corr ../o5/corr_G2_{cls}_k85_c3.npz --out corrupt_k85.json > corrupt_k85.log 2>&1
echo DONE > corrupt.done
wait
