#!/bin/bash
# regression: old (L-prism v5) vs new (Fichera) certifier on cube (n=16 data rec.npz) and L-prism (L7) data; inputs read-only
cd ~/App/lbbFichera/work/reg
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbFichera/env/bin/python
CUBE=~/App/lbbcert_r6/work/rec.npz; LP=~/App/lbbLcert/work/lprism_L7.npz; C94=~/App/lbbLcert/work/c94/corr_d1c0_0010_k94.npz
sha256sum $CUBE $LP $C94 > reg_inputs.sha256
for V in old new; do
  if [ $V = old ]; then S=~/App/lbbFichera/code/base_lprism_v5/lc_cert2.py; else S=~/App/lbbFichera/code/certF/lc_cert2.py; fi
  /usr/bin/time -v $PY $S oracle --data $CUBE --kappa0 769/1000 --classes 000 --procs 16 --lr 2 --epsc 0.15 --mu 2 --corr cube_${V}_{cls}.npz --out cube_${V}.json > cube_${V}.log 2>&1
  /usr/bin/time -v $PY $S certify --data $LP --kappa0 94/100 --diag 1 --cref 0 --classes 0010 --lr 2 --lmaxc 3 --lmax 4 --epsc 0.15 --mu 2 --corr $C94 --procs 16 --out lp_${V}.json > lp_${V}.log 2>&1
done
sha256sum cube_old_000.npz cube_new_000.npz > reg_outputs.sha256
echo DONE > reg.done
