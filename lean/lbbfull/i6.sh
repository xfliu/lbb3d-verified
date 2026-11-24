export PATH=$HOME/.elan/bin:$PATH
cd /mnt/ssd2T-2/xfliu/lean/projects/lbbfull
( taskset -c 0-7 nice -n 10 lake build LbbFull.Sqf64Inst 2>&1 | grep -v '^trace' | grep -v 'Note:\|Hint:\|linter' ) 2>&1 | grep -A14 'Sqf64Inst\|error' | grep -v 'deprecated\|̵\|^$' | tail -60
echo __DONE__
