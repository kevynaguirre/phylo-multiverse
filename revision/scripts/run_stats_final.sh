#!/bin/bash
cd /home/user/work; export PATH=/opt/mm/root/envs/phylo/bin:$PATH; O=/home/user/rev_out/final; mkdir -p $O
python permanova_tables.py exp2 $O 0-9 > $O/log_exp2_09.txt 2>&1
python permanova_tables.py exp2mm $O 0-9 > $O/log_exp2mm_09.txt 2>&1
python dsi_decomp.py exp2 $O 0-9 > $O/log_dsi2.txt 2>&1
python bootstrap_power.py $O 0-9 2000 400 > $O/log_bp_09.txt 2>&1
python permanova_tables.py exp3 $O > $O/log_exp3.txt 2>&1
cd /home/user/multiverso && sed -i 's/^replicates: .*/replicates: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]/' workflow/config_reps.yaml && REPS_OUT=$O/analysis_reps10 python workflow/scripts/analyze_reps.py > $O/analysis_reps10_stdout.txt 2>&1
echo DONE > $O/done
