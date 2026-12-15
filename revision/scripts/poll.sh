#!/bin/bash
if grep -q "disjoint concat exit" /home/user/grad/grad_rev.log && [ ! -e /home/user/grad/HOLD ] && ! grep -q DONE /home/user/multiverso/std.log 2>/dev/null; then
  touch /home/user/grad/HOLD; pkill -f run_grad_rev.sh; pkill -f Snakefile_grad; sleep 5; pkill -f "gconcat/.*-all"; echo "HOLD set" >> /home/user/grad/grad_rev.log
fi
/home/user/work/relaunch.sh > /dev/null 2>&1
date -u; echo seeds $(ls /home/user/multiverso/results/std/seeds/*/*.treefile 2>/dev/null | wc -l) std2 $(grep -l "Total wall" /home/user/multiverso/results/std/ctree2/*/*.log 2>/dev/null | wc -l); tail -1 /home/user/multiverso/std2.log
C20=$(pgrep -f "iqtree3 -s results/concat/.*C20" | head -5)
BIG=$(pgrep -f "iqtree3 -s results/gconcat/.*(d400|-all)")
if [ -n "$C20" ]; then
  if [ -n "$BIG" ]; then for p in $C20; do kill -STOP $p; done; echo "C20 paused"; else for p in $C20; do kill -CONT $p; done; fi
fi
