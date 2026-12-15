#!/bin/bash
# cheap revision statistics on existing trees (rerun later with r0-9)
cd /home/user/work; export PATH=/opt/mm/root/envs/phylo/bin:$PATH; O=/home/user/rev_out
[ -s $O/permanova_exp1.tsv ] || python permanova_tables.py exp1 $O > $O/log_exp1.txt 2>&1
python permanova_tables.py exp2 $O 0-5 > $O/log_exp2_05.txt 2>&1
python permanova_tables.py exp1mm $O > $O/log_exp1mm.txt 2>&1
python permanova_tables.py exp2mm $O 0-5 > $O/log_exp2mm.txt 2>&1
python permanova_tables.py exp3 $O > $O/log_exp3.txt 2>&1
python dsi_decomp.py exp1 $O > $O/log_dsi1.txt 2>&1
python bootstrap_power.py $O 0-5 2000 400 > $O/log_bp_05.txt 2>&1
echo DONE > $O/stats_done
