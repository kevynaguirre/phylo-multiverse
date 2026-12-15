#!/bin/bash
# Reviewer-2 revision runs (resumable). Order: reps r6-r9, then Exp 1 with new OrthoFinder pools.
set -u
cd /home/user/multiverso
export PATH=/opt/mm/root/envs/phylo/bin:$PATH
log(){ echo "[$(date -u +%F %H:%M:%S)] $*" >> rev.log; }
sync(){ tar czf /tmp/rev_snap.tgz rev.log workflow results/loci results/*/*-r[0-9]* 2>/dev/null && cp /tmp/rev_snap.tgz /mnt/project-files/multiverso/revision/rev_snapshot.tgz; }
( while true; do sleep 1800; sync; done ) & SYNCPID=$!
for c in "$@"; do
  log "snakemake $c start"
  snakemake -s workflow/Snakefile --configfile workflow/config_$c.yaml -j 4 --resources mem_gb=14 --keep-going --rerun-incomplete --rerun-triggers mtime --quiet rules > snakemake_$c.log 2>&1
  log "snakemake $c exit $?"
done
kill $SYNCPID; sync; log DONE
