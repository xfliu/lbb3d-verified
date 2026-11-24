#!/bin/bash
cd /mnt/ssd2T-2/xfliu/lean/projects/lbbcheck
export PATH=$HOME/.elan/bin:$PATH

mkdir -p run256 && cd run256
rm -f cert_mw_sqf256_n2b_export.log cert_mw_sqf256_n2b_export.out lbbx_sqf256_n2_*
cp -n /mnt/ssd2T-2/lbbcert/r4/sqf_n256.npz .
sha256sum sqf_n256.npz ../verifier/lbb_polygon_certify.py > sha_inputs.txt
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 LBB_THREADS=2
PY=/mnt/ssd2T-2/lbbcert/env/bin/python
/usr/bin/time -v taskset -c 0-15 $PY ../verifier/lbb_polygon_certify.py --data sqf_n256.npz --weight matrix --kappa0 3979/6250 --nref 2 --procs 4 --log cert_mw_sqf256_n2b_export.log --export lbbx_sqf256_n2 > cert_mw_sqf256_n2b_export.out 2>&1
echo "EXIT $?" >> cert_mw_sqf256_n2b_export.out
cd ..

echo EXP256_DONE >> logs/exp256.status
