#!/bin/bash
# self-checks for kappa0 = 87/100 on ssh:hpc: Monte Carlo (binding class Q0, certificate corrector) and corrupted correctors (c90 configuration, same data V4)
cd /mnt/ssd2T-2/lbbFichera/work/sc87
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=/mnt/ssd2T-2/lbbcert/env/bin/python; S=/mnt/ssd2T-2/lbbFichera/code/certF/lc_cert2.py; M=/mnt/ssd2T-2/lbbFichera/code/certF/lc_mc.py
X=/home/xfliu/scratch2/lbbFichera/xfer
cat $X/c87Q0_0? > corr_c87_Q0.npz; cat $X/c90Q0_0? > corr_c90_Q0.npz; cp $X/c90S1_00 corr_c90_S1.npz; cp ../st4/fichera_V4.npz .
sha256sum fichera_V4.npz corr_c87_Q0.npz corr_c90_Q0.npz corr_c90_S1.npz $S $M /mnt/ssd2T-2/lbbFichera/code/certF/*.py > sc87_inputs.sha256
(for SEED in 11 12; do /usr/bin/time -v $PY $M --data fichera_V4.npz --corr corr_c87_Q0.npz --cls Q0 --kappa0 87/100 --cref 0 --npt 64 --procs 6 --mu 2 --seed $SEED --out mc_k87_Q0_s$SEED.json > mc_k87_Q0_s$SEED.log 2>&1; done; echo DONE > mc.done) &
/usr/bin/time -v $PY $S certify --data fichera_V4.npz --kappa0 9/10 --procs 16 --cref 0 --classes S1,Q0 --lr 2 --lmaxc 3 --lmax 4 --epsc 0.15 --mu 2 --corrupt 0.01 --corr corr_c90_{cls}.npz --out corrupt_k90.json > corrupt_k90.log 2>&1
echo DONE > corrupt.done
wait
