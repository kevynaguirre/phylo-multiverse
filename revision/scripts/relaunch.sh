#!/bin/bash
# Relaunch all revision drivers after a container restart
export PATH=/opt/mm/root/envs/phylo/bin:$PATH
cd /home/user/multiverso
for c in reps10 exp1new; do snakemake -s workflow/Snakefile --configfile workflow/config_$c.yaml --unlock -q >/dev/null 2>&1; done
snakemake -s workflow/Snakefile_std --unlock -q >/dev/null 2>&1
(cd /home/user/grad && snakemake -s workflow/Snakefile_grad --unlock -q >/dev/null 2>&1)
grep -q "DONE" rev.log || pgrep -f run_rev.sh >/dev/null || (setsid nohup ./run_rev.sh reps10 exp1new > /dev/null 2>&1 &)
grep -q DONE /home/user/grad/grad_rev.log 2>/dev/null || pgrep -f run_grad_rev.sh >/dev/null || (cd /home/user/grad && setsid nohup ./run_grad_rev.sh > /dev/null 2>&1 &)
grep -q DONE std.log 2>/dev/null || pgrep -f run_std.sh >/dev/null || (setsid nohup ./run_std.sh > /dev/null 2>&1 &)
sleep 3; pgrep -fa "run_|snakemake|watch_side" | cut -c1-90
pgrep -f run_fix.sh >/dev/null || (cd /home/user/multiverso && setsid nohup ./run_fix.sh > /dev/null 2>&1 &)
if pgrep -f run_rev.sh >/dev/null && ! pgrep -f "Snakefile_std -j 1" >/dev/null; then
  cd /home/user/multiverso; T=$(for o in of_strict of_relaxed busco; do for r in 0 1 2; do for c in 0 10 50; do echo -n "results/std/astral/$o-r$r/MFP_c$c.tre "; done; done; done)
  (setsid nohup snakemake -s workflow/Snakefile_std -j 1 --nolock --keep-going --rerun-incomplete --rerun-triggers mtime --quiet rules -- $T > snakemake_std_side.log 2>&1 &)
fi
