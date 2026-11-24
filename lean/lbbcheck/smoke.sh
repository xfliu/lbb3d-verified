#!/bin/bash
cd /mnt/ssd2T-2/xfliu/lean/projects/lbbcheck
export PATH=$HOME/.elan/bin:$PATH
elan show > smoke.log 2>&1
/usr/bin/time -v lake env lean Smoke.lean >> smoke.log 2>&1; echo "EXIT $?" >> smoke.log
echo SMOKE_DONE >> smoke.log
