# Revision (IJMS ijms-4757930, December 2026)

New analyses run in response to the reviewers. Supplementary Tables S2–S10 of the revised manuscript summarise these files.

**Experiment 1 in the revised manuscript.** The OrthoFinder pools of the original Experiment 1 (933 strict and 1,709 relaxed loci) were built from the MCL-stage orthogroups of an OrthoFinder run that had not completed its final stage. The revised manuscript uses only the complete OrthoFinder 3.2 output (1,027 strict and 1,932 relaxed loci) in all experiments. Experiment 1 was therefore repeated with strict and relaxed samples drawn from the complete pools (the first Experiment 2 subsample of each criterion) and the unchanged BUSCO sample.

- `trees/exp1_complete_pools/`: the 180 Experiment 1 trees used in the revised manuscript (concatenation trees with gCF/sCF and ASTRAL trees, by criterion/aligner/trimming).
- `trees/exp2_extra_subsamples/`: four additional independent 50-locus subsamples per orthology criterion (r6–r9), bringing Experiment 2 to ten subsamples (300 trees).
- `trees/standard_search_and_seeds/`: ten fast-search seeds per subsample (`seeds/`), standard IQ-TREE searches with two independent runs (`ctree2/`), standard-search gene trees with UFBoot and SH-aLRT (`gt/`) and ASTRAL trees from them with branches below 0, 10 and 50% UFBoot collapsed (`astral/`, `_c0`, `_c10`, `_c50`).
- `trees/exp3_disjoint/`: Experiment 3 with disjoint (non-overlapping) locus subsamples.
- `trees/complete_pools/`: concatenation (LG+G4 and ModelFinder) and ASTRAL trees for the complete pools of all three orthology criteria.
- `results/exp1_complete_pools/`: Experiment 1 tree table, clade frequencies, RF matrix, variance partitioning, PERMANOVA tables (four distances), method-versus-model split, eigenvalue diagnostics and DSI decomposition.
- `results/final/`: Experiment 2 with ten subsamples (PERMANOVA, method versus model, cluster bootstrap, power simulation, DSI decomposition) and Experiment 3.
- `results/of_pools/`: reconstruction of the MCL-stage and final OrthoFinder pools and the locus-by-locus correspondence of the original Experiment 1 loci.
- `results/original_exp1_mcl_pools/`: analyses of the original Experiment 1 (MCL-stage pools), kept for transparency only; not used in the revised manuscript.
- `results/`: other files: locus-pool characteristics (`pools/`), overlap and disjoint-subsample comparisons (`overlap/`), standard-search comparisons (`std/`), complete-pool tree distances (`fullpool/`), the analysis without C20 (`noC20/`) and the first six-subsample analyses of Experiment 2 (`*_r0-5`).
- `scripts/`: scripts used to run and analyse the above and to build the revised manuscript, supplementary tables and response letter.
- `results/round2/`: second review round. `exp2_without_overlapping_subsamples.tsv`: nested test of the orthology criterion in Experiment 2 after excluding the subsamples that share most loci between criteria; `clade_orthology_nested_test.tsv`: the same test for the presence of each clade. Both are produced by `scripts/round2_analyses.py`.
