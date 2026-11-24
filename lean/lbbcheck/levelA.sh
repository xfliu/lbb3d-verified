#!/bin/bash
cd /mnt/ssd2T-2/xfliu/lean/projects/lbbcheck
export PATH=$HOME/.elan/bin:$PATH
( /usr/bin/time -f 'WALL %e s  MAXRSS %M KB' lake env lean Lbbcheck/LevelA.lean ) > logs/levelA_build.log 2>&1; echo "EXIT $?" >> logs/levelA_build.log
echo LEVELA_DONE >> logs/levelA.status
