#!/bin/bash
# self-checks (refusals) on the certificate data G2 (sha256 fa851496...), certifier certF
cd /mnt/ssd2T-2/lbbFichera/work/st
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=/mnt/ssd2T-2/lbbcert/env/bin/python; S=/mnt/ssd2T-2/lbbFichera/code/certF/lc_cert2.py
sha256sum ../d6/G2.npz $S /mnt/ssd2T-2/lbbFichera/code/certF/*.py > st_inputs.sha256
C="--data ../d6/G2.npz --mu 2 --cref 0"
/usr/bin/time -v $PY $S certify $C --kappa0 802453899040/1000000000000 --procs 4 --classes S1,Q0 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --out ref_klow.json > ref_klow.log 2>&1
/usr/bin/time -v $PY $S certify $C --kappa0 4/5 --procs 4 --classes S1,Q0 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --out ref_k80.json > ref_k80.log 2>&1
/usr/bin/time -v $PY $S build $C --kappa0 41/50 --procs 16 --classes Q0 --lr 2 --lmaxc 2 --lmax 2 --epsc 0.15 --out pd_k82.json > pd_k82.log 2>&1
/usr/bin/time -v $PY $S build $C --kappa0 819/1000 --procs 16 --classes Q0 --lr 2 --lmaxc 2 --lmax 2 --epsc 0.15 --out pd_k819.json > pd_k819.log 2>&1
/usr/bin/time -v $PY $S build $C --pdtest 1 --kappa0 4/5 --procs 16 --classes Q0 --lr 2 --lmaxc 2 --lmax 2 --epsc 0.15 --out pd_k80.json > pd_k80.log 2>&1
/usr/bin/time -v $PY $S build $C --kappa0 83/100 --procs 16 --classes Q0 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.05 --out pdfloor_k83.json > pdfloor_k83.log 2>&1
echo DONE > st.done
