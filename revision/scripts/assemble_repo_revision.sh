#!/bin/bash
# Copy new revision trees, result tables and scripts into the GitHub repo (revision/ folder)
set -e
R=/home/user/phylo-multiverse/revision
mkdir -p $R/trees $R/results $R/scripts
cp_trees () { # src dest
  mkdir -p "$R/trees/$2"
  (cd "$1" && find . -type f \( -name '*.treefile' -o -name '*.tre' -o -name '*.iqtree' -o -name '*.cf.cf.tree' \) -exec cp --parents {} "$R/trees/$2/" \;)
}
mkdir -p $R/trees/exp1_complete_pools; (cd /home/user/exp1new/results && find -L ctree astral -type f \( -name "*.treefile" -o -name "*.tre" -o -name "*.cf.cf.tree" \) -exec cp --parents {} "$R/trees/exp1_complete_pools/" \;)
for r in r6 r7 r8 r9; do for c in busco of_strict of_relaxed; do
  for k in astral ctree; do [ -d /home/user/multiverso/results/$k/$c-$r ] && mkdir -p $R/trees/exp2_extra_subsamples/$k && cp_trees /home/user/multiverso/results/$k/$c-$r exp2_extra_subsamples/$k/$c-$r; done; done; done
cp_trees /home/user/multiverso/results/std standard_search_and_seeds
cp_trees /home/user/grad/results/dastral exp3_disjoint/astral
for d in /home/user/grad/results/gctree/*-d*; do cp_trees $d exp3_disjoint/concat/$(basename $d); done
for d in /home/user/grad/results/gctree/*-all /home/user/grad/results/gastral/*-all; do cp_trees $d complete_pools/$(basename $(dirname $d))/$(basename $d); done
cp -r /home/user/rev_out/. $R/results/; rm -f $R/results/stats_done
cp /home/user/work/*.py /home/user/work/*.sh $R/scripts/; cp -f /mnt/project-files/multiverso/revision/scripts/*.py /mnt/project-files/multiverso/revision/scripts/*.sh $R/scripts/
find $R -name __pycache__ -prune -exec rm -rf {} +
du -sh $R; find $R/trees -type f | wc -l
