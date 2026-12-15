# Revision (IJMS ijms-4757930, December 2026)

New analyses run in response to the reviewers. Supplementary Tables S2–S12 summarise these files.

- `trees/exp1_new_orthofinder_pools/`: Experiment 1 repeated with loci drawn from the final OrthoFinder 3.2 pools (1,027 strict, 1,932 relaxed).
- `trees/exp2_extra_subsamples/`: four additional independent 50-locus subsamples per orthology criterion (r6–r9), bringing Experiment 2 to ten subsamples (300 trees).
- `trees/standard_search_and_seeds/`: ten fast-search seeds per subsample (`seeds/`), standard IQ-TREE searches with two independent runs (`ctree2/`), standard-search gene trees with UFBoot and SH-aLRT (`gt/`) and ASTRAL trees from them with branches below 0, 10 and 50% UFBoot collapsed (`astral/`, `_c0`, `_c10`, `_c50`).
- `trees/exp3_disjoint/`: Experiment 3 with disjoint (non-overlapping) locus subsamples.
- `trees/complete_pools/`: concatenation (LG+G4 and ModelFinder) and ASTRAL trees for the complete pools of all three orthology criteria.
- `results/`: PERMANOVA/dbRDA tables for four distances, eigenvalue diagnostics, method-versus-model split, cluster bootstrap and power simulation, locus-pool characteristics, DSI decomposition, overlap and disjoint-subsample comparisons, standard-search comparisons, complete-pool tree distances, and the OrthoFinder MCL-versus-final pool comparison (`of_pools/`).
- `scripts/`: scripts used to run and analyse the above.
