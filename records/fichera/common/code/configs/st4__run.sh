#!/bin/bash
# self-checks (refusals) on the kappa0 = 87/100 certificate data V4 (sha256 fa2... see st4_inputs.sha256), certifier certF
cd /mnt/ssd2T-2/lbbFichera/work/st4
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=/mnt/ssd2T-2/lbbcert/env/bin/python; S=/mnt/ssd2T-2/lbbFichera/code/certF/lc_cert2.py
cp /home/xfliu/scratch2/lbbFichera/V4.npz fichera_V4.npz
sha256sum fichera_V4.npz /mnt/ssd2T-2/lbbFichera/code/certF/*.py > st4_inputs.sha256
C="--data fichera_V4.npz --mu 2 --cref 0"
P="--lr 2 --lmaxc 4 --lmax 5 --epsc 0.05"
/usr/bin/time -v $PY $S certify $C --kappa0 802453899040/1000000000000 --procs 4 --classes S1,Q0 $P --corr x_{cls}.npz --out ref_klow.json > ref_klow.log 2>&1
/usr/bin/time -v $PY $S certify $C --kappa0 4/5 --procs 4 --classes S1,Q0 $P --corr x_{cls}.npz --out ref_k80.json > ref_k80.log 2>&1
/usr/bin/time -v $PY $S certify $C --kappa0 17/20 --procs 16 --classes S1,Q0 $P --corr x_{cls}.npz --out ref_k85.json > ref_k85.log 2>&1
/usr/bin/time -v $PY $S build $C --kappa0 849/1000 --procs 16 --classes Q0 --lr 2 --lmaxc 2 --lmax 2 --epsc 0.15 --out pd_k849.json > pd_k849.log 2>&1
/usr/bin/time -v $PY $S build $C --pdtest 1 --kappa0 4/5 --procs 16 --classes Q0 --lr 2 --lmaxc 2 --lmax 2 --epsc 0.15 --out pd_k80.json > pd_k80.log 2>&1
echo DONE > st4.done
