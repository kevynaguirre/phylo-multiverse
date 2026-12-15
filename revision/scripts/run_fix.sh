#!/bin/bash
# re-run reps10 jobs killed by OOM (2 C20 trees), after all other drivers end
cd /home/user/multiverso; export PATH=/opt/mm/root/envs/phylo/bin:$PATH
while pgrep -f "run_rev.sh|run_grad_rev.sh|run_std.sh" > /dev/null; do sleep 120; done
snakemake -s workflow/Snakefile --configfile workflow/config_reps10.yaml -j 4 --resources mem_gb=14 --keep-going --rerun-incomplete --rerun-triggers mtime --quiet rules > snakemake_reps10_fix.log 2>&1
echo "[$(date -u '+%F %T')] reps10 fix exit $?" >> rev.log
