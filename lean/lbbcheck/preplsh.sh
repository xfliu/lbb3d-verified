#!/bin/bash
cd /mnt/ssd2T-2/xfliu/lean/projects/lbbcheck
export PATH=$HOME/.elan/bin:$PATH
cd run_lsh_n2 && OPENBLAS_NUM_THREADS=4 /usr/bin/time -f 'WALL %e s MAXRSS %M KB' taskset -c 0-7 /mnt/ssd2T-2/lbbcert/env/bin/python ../scripts/prep_proposal.py lbbx_lsh_n2_k1019_1250.txt ../data/prop_lsh_n2_k1019_1250.txt > ../logs/prep_lsh_n2.log 2>&1; ln -sf ../run_lsh_n2/lbbx_lsh_n2_k1019_1250.txt ../data/lbbx_lsh_n2_k1019_1250.txt; cd ..
echo PREPLSH_DONE >> logs/preplsh.status
