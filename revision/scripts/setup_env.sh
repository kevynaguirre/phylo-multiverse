#!/bin/bash
set -x
cd /opt/mm
curl -sL https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.10.0-0.tar.bz2 | tar xj bin/micromamba
export MAMBA_ROOT_PREFIX=/opt/mm/root
./bin/micromamba create -y -n phylo -c conda-forge -c bioconda \
  python=3.11 "orthofinder=3.2" "diamond=2.2.8" "mafft=7.526" "muscle=5.2" "famsa=2.4.1" \
  "trimal=1.5.1" "clipkit=2.14.0" "bmge=1.12" "iqtree=3.1.4" "aster=1.25" "dendropy=5.1.3" "snakemake=9.27.2" \
  numpy scipy pandas matplotlib scikit-bio openpyxl > /opt/mm/create.log 2>&1
echo EXIT $? >> /opt/mm/create.log
./bin/micromamba create -y -n busco -c conda-forge -c bioconda "busco=5.8.3" > /opt/mm/busco.log 2>&1; echo EXIT $? >> /opt/mm/busco.log
