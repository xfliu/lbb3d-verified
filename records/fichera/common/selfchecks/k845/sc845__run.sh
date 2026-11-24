#!/bin/bash
# Monte Carlo of the binding class Q0 at kappa0 = 169/200 (data G2) with the c845 certificate corrector
cd ~/App/lbbFichera/work/sc845
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python; M=~/App/lbbFichera/code/certF/lc_mc.py
sha256sum ../c845/fichera_G2.npz ../c845/corr_c845_Q0.npz ~/App/lbbFichera/code/certF/*.py > sc845_inputs.sha256
for SEED in 11 12; do /usr/bin/time -v $PY $M --data ../c845/fichera_G2.npz --corr ../c845/corr_c845_Q0.npz --cls Q0 --kappa0 169/200 --cref 0 --npt 32 --procs 8 --mu 2 --seed $SEED --out mc_k845_Q0_s$SEED.json > mc_k845_Q0_s$SEED.log 2>&1; done
echo DONE > mc.done
