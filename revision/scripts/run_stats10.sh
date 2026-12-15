#!/bin/bash
cd /home/user/work; export PATH=/opt/mm/root/envs/phylo/bin:$PATH; O=/home/user/rev_out/noC20; mkdir -p $O
export EXCL_INF=concat_C20
python permanova_tables.py exp2 $O 0-9 > $O/log_exp2_09.txt 2>&1
python dsi_decomp.py exp2 $O 0-9 > $O/log_dsi2.txt 2>&1
python bootstrap_power.py $O 0-9 2000 400 > $O/log_bp_09.txt 2>&1
echo DONE > $O/done
