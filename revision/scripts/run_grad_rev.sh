#!/bin/bash
# Reviewer 2 remarks 7 (disjoint subsamples, concatenation) and 8 (full-pool concatenation). Resumable.
set -u
cd /home/user/grad
export PATH=/opt/mm/root/envs/phylo/bin:$PATH
log(){ echo "[$(date -u '+%F %T')] $*" >> grad_rev.log; }
while pgrep -f run_rev.sh > /dev/null; do sleep 120; done
sync(){ tar czf /tmp/gradrev_snap.tgz grad_rev.log workflow results/grad results/gctree results/gastral results/galn 2>/dev/null && cp /tmp/gradrev_snap.tgz /mnt/project-files/multiverso/revision/gradrev_snapshot.tgz; }
( while true; do sleep 1800; sync; done ) & SYNCPID=$!
T=$(ls results/grad/*-d*.txt | xargs -n1 basename | sed 's/.txt$//' | awk '{print "results/gctree/"$1"/LG.treefile results/gctree/"$1"/MFP.treefile"}')
log "disjoint concat start"
snakemake -s workflow/Snakefile_grad -j 4 --keep-going --rerun-incomplete --rerun-triggers mtime --quiet rules -- $T > snakemake_disjoint.log 2>&1
log "disjoint concat exit $?"
for s in of_relaxed busco; do for m in LG MFP; do
  log "full pool $s $m start"
  snakemake -s workflow/Snakefile_grad -j 4 --keep-going --rerun-incomplete --rerun-triggers mtime --quiet rules -- results/gctree/$s-all/$m.treefile > snakemake_full_${s}_$m.log 2>&1
  log "full pool $s $m exit $?"
done; done
kill $SYNCPID; sync; log DONE
