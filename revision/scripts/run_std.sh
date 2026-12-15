#!/bin/bash
# Reviewer 2 remark 6: standard searches (queued after the other revision runs). Resumable.
set -u
cd /home/user/multiverso
export PATH=/opt/mm/root/envs/phylo/bin:$PATH
log(){ echo "[$(date -u '+%F %T')] $*" >> std.log; }
while pgrep -f "run_rev.sh|run_grad_rev.sh" > /dev/null; do sleep 120; done
sync(){ tar czf /tmp/std_snap.tgz std.log workflow results/std 2>/dev/null && cp /tmp/std_snap.tgz /mnt/project-files/multiverso/revision/std_snapshot.tgz; }
( while true; do sleep 1800; sync; done ) & SYNCPID=$!
log "std start"
snakemake -s workflow/Snakefile_std -j 4 --resources mem_gb=14 --keep-going --rerun-incomplete --rerun-triggers mtime --quiet rules > snakemake_std.log 2>&1
log "std exit $?"
kill $SYNCPID; sync; log DONE
