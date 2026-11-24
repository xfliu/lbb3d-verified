#!/bin/bash
cd /mnt/ssd2T-2/xfliu/lean/projects/lbbcheck
export PATH=$HOME/.elan/bin:$PATH
cd run256 && OPENBLAS_NUM_THREADS=1 taskset -c 0-15 /mnt/ssd2T-2/lbbcert/env/bin/python ../scripts/ref_check.py lbbx_sqf256_n2_k3979_6250.txt > ../logs/ref256.log 2>&1; cd ..
echo REF256_DONE >> logs/ref256.status
