#!/bin/bash
# OrthoFinder reproducibility tests: run <name> <envpath>
cd /home/user/ofx
for spec in "$@"; do
  name=${spec%%:*}; env=${spec#*:}
  [ -s $name/done ] && continue
  rm -rf $name; mkdir -p $name; cp -r /home/user/multiverso/data/proteomes $name/proteomes
  echo "[$(date -u)] start $name" >> of.log
  PATH=$env/bin:$PATH orthofinder -f $name/proteomes -t 2 -a 1 -S diamond > $name/stdout.txt 2>&1
  echo "[$(date -u)] end $name exit $?" >> of.log; touch $name/done
done
