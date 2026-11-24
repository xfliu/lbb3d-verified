#!/bin/bash
# Phase A: refusal tests and PD floor of the certifier's exact weight (box B20 data). ORIG = certifier that produced the certificate.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY=/home/xfliu/App/lbbaudit/env/bin/python; ORIG=/home/xfliu/App/lbbaudit/code; R2=/home/xfliu/App/lbbaudit/code_r2; H=/home/xfliu/App/lbbaudit/host
cd /home/xfliu/App/lbbaudit/work
OPT="--lr 2 --epsc 0.15 --mu 2"; NP=32
T="/usr/bin/time -v"
sha256sum box_B20.npz $ORIG/*.py $R2/*.py > phaseA.sha256
# A1/A2: at the coded threshold and below the PD floor: threshold refusal (instant)
$T $PY $ORIG/lc_cert2.py certify --data box_B20.npz --kappa0 856899468588/1000000000000 --procs 4 $OPT --classes 011 --corr corr_B20_{cls}.npz --out A1_thr.json > A1_thr.log 2>&1
$T $PY $ORIG/lc_cert2.py certify --data box_B20.npz --kappa0 849/1000 --procs 4 $OPT --classes 011 --corr corr_B20_{cls}.npz --out A2_849.json > A2_849.log 2>&1
# A10/A11: revised certifier r2: threshold = 0.856921056806 and octant check
$T $PY $R2/lc_cert2.py certify --data box_B20.npz --kappa0 856921056806/1000000000000 --procs 4 $OPT --classes 011 --corr corr_B20_{cls}.npz --out A10_r2_lb.json > A10_r2_lb.log 2>&1
$PY -c "import numpy as np; d=dict(np.load('box_B20.npz',allow_pickle=True)); d['octant_hi_num']=np.array([4096,4096,2048]); np.savez('mut_hi_1_1_h.npz',**d)"
$T $PY $R2/lc_cert2.py certify --data mut_hi_1_1_h.npz --kappa0 87/100 --procs 4 $OPT --classes 011 --corr corr_B20_{cls}.npz --out A11_r2_hi.json > A11_r2_hi.log 2>&1
$T $PY $ORIG/lc_cert2.py certify --data mut_hi_1_1_h.npz --kappa0 87/100 --procs 4 $OPT --classes 011 --corr corr_B20_{cls}.npz --out A11_orig_hi.json > A11_orig_hi.log 2>&1
rm -f mut_hi_1_1_h.npz
# A8: rebuild at the certified kappa0 (reproduce pieces and min eigenvalue of B_P)
$T $PY $ORIG/lc_cert2.py build --data box_B20.npz --kappa0 87/100 --procs $NP $OPT --out A8_build_870.json > A8_build_870.log 2>&1
# A6/A7: just below the certified kappa0 (PD floor of the exact weight)
$T $PY $ORIG/lc_cert2.py build --data box_B20.npz --kappa0 8699/10000 --procs $NP $OPT --out A6_build_8699.json > A6_build_8699.log 2>&1
$T $PY $ORIG/lc_cert2.py build --data box_B20.npz --kappa0 86995/100000 --procs $NP $OPT --out A7_build_86995.json > A7_build_86995.log 2>&1
# A4/A5: TEST harness (threshold disabled) below the float PD floor 0.8498 of the design: the exact PD check must refuse
CODE_DIR=$ORIG TEST_KL=0 $T $PY $H/wrap_kl.py build --data box_B20.npz --kappa0 849/1000 --procs $NP $OPT --out A4_test_849.json > A4_test_849.log 2>&1
CODE_DIR=$ORIG TEST_KL=0 $T $PY $H/wrap_kl.py build --data box_B20.npz --kappa0 8495/10000 --procs $NP $OPT --out A5_test_8495.json > A5_test_8495.log 2>&1
# A9: r2 build at the certified kappa0 (new checks pass)
$T $PY $R2/lc_cert2.py build --data box_B20.npz --kappa0 87/100 --procs $NP $OPT --out A9_r2_build_870.json > A9_r2_build_870.log 2>&1
# A3: ORIGINAL certifier at the rigorous lower bound 0.856921056806 (above its coded threshold): class 011 with a fresh oracle
$T $PY $ORIG/lc_cert2.py run --data box_B20.npz --kappa0 856921056806/1000000000000 --procs $NP $OPT --classes 011 --corr corrLB_{cls}.npz --out A3_lb_011.json > A3_lb_011.log 2>&1
echo DONE > phaseA.done
