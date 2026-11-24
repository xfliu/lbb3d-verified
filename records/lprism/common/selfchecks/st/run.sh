#!/bin/bash
cd ~/App/lbbLcert/work/st
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=~/App/lbbLcert/env/bin/python; S=~/App/lbbLcert/work/v4/certL/lc_cert2.py
C="--data ../lprism_L7.npz --diag 1 --mu 2"
$PY $S certify $C --kappa0 913334979008/1000000000000 --procs 4 --classes 0000,0001,0010,0011 --cref 1 --lr 3 --lmaxc 4 --lmax 5 --epsc 0.03 --out ref_klow.json > ref_klow.log 2>&1
$PY $S certify $C --kappa0 89/100 --procs 4 --classes 0000,0001,0010,0011 --cref 1 --lr 3 --lmaxc 4 --lmax 5 --epsc 0.03 --out ref_k89.json > ref_k89.log 2>&1
$PY $S certify $C --kappa0 9133/10000 --procs 4 --classes 0000,0001,0010,0011 --cref 1 --lr 3 --lmaxc 4 --lmax 5 --epsc 0.03 --out ref_k9133.json > ref_k9133.log 2>&1
/usr/bin/time -v $PY $S build $C --pdtest 1 --kappa0 89/100 --procs 8 --cref 0 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.15 --out pd_k89.json > pd_k89.log 2>&1
/usr/bin/time -v $PY $S build $C --pdtest 1 --kappa0 8949/10000 --procs 8 --cref 0 --lr 2 --lmaxc 4 --lmax 5 --epsc 0.15 --out pd_k8949.json > pd_k8949.log 2>&1
echo DONE > st.done
