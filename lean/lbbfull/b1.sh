export PATH=$HOME/.elan/bin:$PATH
cd /mnt/ssd2T-2/xfliu/lean/projects/lbbfull
taskset -c 0-7 nice -n 10 lake build LbbFull.Bridge 2>&1 | grep -v '^trace' | grep -v 'warning\|Note:\|Hint:\|linter' | tail -60; echo BUILD_EXIT ${PIPESTATUS[0]}
echo __DONE__
