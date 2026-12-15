"""Supplementary Tables S2-S12 for the revised manuscript (Reviewer 2) -> one .xlsx, one sheet per table.
Usage: python3 build_supp.py <out.xlsx>"""
import sys, os
import pandas as pd

RO = "/home/user/rev_out"; FI = f"{RO}/final"
OUT = sys.argv[1]


def rd(p, **kw):
    return pd.read_csv(p, sep="\t", **kw) if os.path.exists(p) and os.path.getsize(p) > 1 else None


sheets = []  # (name, title, [(subtitle, df)])

pools = pd.DataFrame([
    dict(source="Experiment 1 (as analysed)", strict=933, relaxed=1709, busco=1947),
    dict(source="OrthoFinder 3.2 rerun, MCL-stage orthogroups (WorkingDirectory clusters)", strict=933, relaxed=1709, busco=None),
    dict(source="OrthoFinder 3.2, final orthogroups (Orthogroups.tsv; Experiments 2 and 3)", strict=1027, relaxed=1932, busco=1947),
])
sheets.append(("S2", "Table S2. Reconstruction of the OrthoFinder pools and membership of the Experiment 1 OrthoFinder loci in the updated pools. "
               "Each Experiment 1 locus was mapped to UniProt accessions by exact sequence match; all 100 loci have exactly the gene membership of a group in the MCL-stage pools and map to a single final orthogroup.",
               [("Pool sizes (loci)", pools), ("Experiment 1 OrthoFinder loci", rd(f"{RO}/of_pools/exp1_loci_membership.tsv"))]))
sheets.append(("S3", "Table S3. Experiment 1 repeated with the strict and relaxed OrthoFinder samples drawn from the updated pools (BUSCO sample unchanged; 180 species trees). PERMANOVA for four distance measures and decision-sensitivity decomposition.",
               [("PERMANOVA", rd(f"{RO}/permanova_exp1new.tsv")), ("Eigenvalues", rd(f"{RO}/eigen_exp1new.tsv")),
                ("Clade frequencies and decomposition", rd(f"{RO}/dsi_decomposition_exp1new.tsv"))]))
sheets.append(("S4", "Table S4. Complete PERMANOVA tables (df, SS, MS, R2, pseudo-F, denominator, permutation scheme, p) for Experiments 1, 2 (ten subsamples per criterion) and 3, for nRF, sqrt(nRF), Lingoes-corrected nRF and the Euclidean distance on the binary bipartition matrix. "
               "Permutation 'raw:[strata]' permutes trees within the listed strata; 'units' permutes whole subsamples among criteria; 'residual' permutes residuals of the reduced model. 999 permutations (the nested orthology test in the main text used 9,999).",
               [("Experiment 1", rd(f"{RO}/permanova_exp1.tsv")), ("Experiment 2", rd(f"{FI}/permanova_exp2_r0-9.tsv")),
                ("Experiment 3", rd(f"{FI}/permanova_exp3.tsv"))]))
sheets.append(("S5", "Table S5. Species-tree method versus substitution model. 2 x 2 subset (concatenation and ASTRAL x LG+G4 and ModelFinder) and the three concatenation models (LG+G4, ModelFinder, C20-PMSF).",
               [("Experiment 1", rd(f"{RO}/permanova_exp1mm.tsv")), ("Experiment 2", rd(f"{FI}/permanova_exp2mm_r0-9.tsv"))]))
eig = [rd(p) for p in (f"{RO}/eigen_exp1.tsv", f"{FI}/eigen_exp2_r0-9.tsv", f"{FI}/eigen_exp3.tsv", f"{RO}/eigen_exp1mm.tsv", f"{FI}/eigen_exp2mm_r0-9.tsv")]
sheets.append(("S6", "Table S6. Eigenvalue spectra of the Gower-centred matrices: number and sum of positive and negative eigenvalues for each experiment and distance measure.",
               [("Eigenvalues", pd.concat([e for e in eig if e is not None], ignore_index=True))]))
sheets.append(("S7", "Table S7. Cluster-bootstrap 95% confidence intervals of the variance components of Experiment 2 (2,000 resamples of subsamples within criteria) and power of the nested orthology test by simulation (400 datasets per cell; 199 permutations).",
               [("Bootstrap confidence intervals", rd(f"{FI}/bootstrap_CI_exp2_r0-9.tsv")), ("Power simulation", rd(f"{FI}/power_exp2_r0-9.tsv"))]))
sheets.append(("S8", "Table S8. Phylogenetic informativeness of the loci of each orthology criterion (500 loci per criterion; all loci of the ten Experiment 2 subsamples), Kruskal-Wallis tests, subsample means and their correlation with the frequency of N1a.",
               [("By criterion", rd(f"{RO}/pools/criterion_summary.tsv")), ("Subsample means", rd(f"{RO}/pools/subsample_means.tsv")),
                ("Correlation with N1a frequency", rd(f"{RO}/pools/N1a_vs_subsample_metrics.tsv")), ("Per locus", rd(f"{RO}/pools/locus_characteristics.tsv"))]))
sheets.append(("S9", "Table S9. Decision-sensitivity indices (overall, method-balanced, per method, without C20) and decomposition of the variance in clade presence into sampling, analytical, interaction and residual components.",
               [("Experiment 1", rd(f"{RO}/dsi_decomposition_exp1.tsv")), ("Experiment 2", rd(f"{FI}/dsi_decomposition_exp2_r0-9.tsv"))]))
ov = [("Mean pairwise overlap", rd(f"{RO}/overlap/overlap_summary.tsv")), ("nRF versus overlap", rd(f"{RO}/overlap/nRF_vs_overlap_summary.tsv")),
      ("Disjoint versus overlapping subsamples", rd(f"{RO}/overlap/disjoint_vs_overlapping.tsv")), ("Pairs", rd(f"{RO}/overlap/pairs_nRF_overlap.tsv"))]
for f in sorted(os.listdir(f"{RO}/overlap")) if os.path.isdir(f"{RO}/overlap") else []:
    if f.startswith("overlap_") and f.endswith("_overlapping.tsv") and "N50" not in f:
        ov.append((f"Overlap matrix {f[8:-16]}", rd(f"{RO}/overlap/{f}")))
sheets.append(("S10", "Table S10. Locus overlap among subsamples of Experiment 3, relationship between overlap and nRF, and analyses of disjoint subsamples.", ov))
sheets.append(("S11", "Table S11. Fast versus standard tree searches (first three Experiment 2 subsamples of each criterion; MAFFT L-INS-i, untrimmed).",
               [("Gene trees", rd(f"{RO}/std/gene_trees.tsv")), ("Species trees", rd(f"{RO}/std/species_trees.tsv"))]))
sheets.append(("S12", "Table S12. Complete-pool species trees (all loci of each orthology pool) and pairwise nRF.",
               [("Trees", rd(f"{RO}/fullpool/full_trees.tsv")), ("nRF", rd(f"{RO}/fullpool/full_nRF.tsv"))]))

with pd.ExcelWriter(OUT, engine="openpyxl") as xw:
    for name, title, blocks in sheets:
        row = 2
        pd.DataFrame([[title]]).to_excel(xw, sheet_name=name, index=False, header=False, startrow=0)
        for sub, df in blocks:
            if df is None:
                continue
            pd.DataFrame([[sub]]).to_excel(xw, sheet_name=name, index=False, header=False, startrow=row)
            df = df.rename(columns={"Unnamed: 0": ""})
            df.round(4).to_excel(xw, sheet_name=name, index=False, startrow=row + 1)
            row += len(df) + 4
print("saved", OUT)
