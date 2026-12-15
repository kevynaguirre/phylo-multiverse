"""Reviewer 2 remark 6: fast vs standard tree search.
Outputs (to /home/user/rev_out/std/): gene_trees.tsv (per locus: logL fast/std, nRF fast-std, mean UFBoot, frac UFBoot<50/<95),
species_trees.tsv (per sub x analysis: nRF fast vs std, logL, n distinct topologies among the 10 runs),
astral_collapse.tsv (nRF among c0/c10/c50 and vs fast ASTRAL), summary.txt"""
import os, re, glob, itertools, sys
import numpy as np, pandas as pd, dendropy
os.chdir("/home/user/multiverso"); OUT = "/home/user/rev_out/std"; os.makedirs(OUT, exist_ok=True)
OUTG = "Lsta"
def clades(path):
    s = open(path).read().strip()
    if not s: return None
    t = dendropy.Tree.get(data=s.split("\n")[0], schema="newick", preserve_underscores=True)
    taxa = frozenset(x.taxon.label for x in t.leaf_node_iter())
    t.encode_bipartitions(); cs = set()
    for b in t.bipartition_encoding:
        side = frozenset(x.label for x in b.leafset_taxa(t.taxon_namespace))
        if OUTG in side or (OUTG not in taxa and min(side) != min(side)): pass
        ref = OUTG if OUTG in taxa else sorted(taxa)[0]
        if ref in side: side = taxa - side
        if 1 < len(side) < len(taxa) - 1: cs.add(side)
    return cs, taxa
def nrf(a, b):
    (ca, ta), (cb, tb) = a, b
    if ta != tb: return np.nan
    n = len(ta); m = 2 * (n - 3)
    return len(ca ^ cb) / m
def logl(path):
    if not os.path.exists(path): return np.nan
    m = re.search(r"Log-likelihood of the tree: (-?[\d.]+)", open(path).read())
    return float(m.group(1)) if m else np.nan
SUBS = [f"{o}-r{r}" for o in ["of_strict", "of_relaxed", "busco"] for r in range(3)]
rows = []
for sub in SUBS:
    for f in sorted(glob.glob(f"results/std/gt/{sub}/MFP/*.treefile")):
        loc = os.path.basename(f)[:-9]
        fast = f"results/gt/{sub}/mafft/none/MFP/{loc}.treefile"
        if not os.path.getsize(f) or not os.path.exists(fast): continue
        a, b = clades(f), clades(fast)
        t = dendropy.Tree.get(path=f, schema="newick", preserve_underscores=True)
        ufb = [float(n.label.split("/")[-1]) for n in t.postorder_internal_node_iter() if n.label and "/" in n.label]
        rows.append(dict(sub=sub, locus=loc, logL_std=logl(f[:-9] + ".iqtree"), logL_fast=logl(fast[:-9] + ".iqtree"),
                         nRF_fast_std=nrf(a, b), ufb_mean=np.mean(ufb), ufb_lt50=np.mean(np.array(ufb) < 50), ufb_lt95=np.mean(np.array(ufb) < 95)))
G = pd.DataFrame(rows); G["dlogL"] = G.logL_std - G.logL_fast
G.to_csv(f"{OUT}/gene_trees.tsv", sep="\t", index=False)
rows = []
for sub in SUBS:
    for cm in ["LG", "MFP"]:
        fz = f"results/ctree/{sub}/mafft/none/{cm}.treefile"; ref = clades(fz)
        seeds = sorted(glob.glob(f"results/std/seeds/{sub}/{cm}_s*.treefile"))
        if seeds:
            cs = [clades(f) for f in seeds]; lls = [logl(f[:-9] + ".iqtree") for f in seeds]
            tops = len(set(frozenset(c[0]) for c in cs))
            rows.append(dict(sub=sub, analysis=f"concat_{cm}_fast_10seeds", n_trees=len(seeds), n_topologies=tops,
                             max_nRF_to_original=max(nrf(c, ref) for c in cs), logL_range=np.nanmax(lls) - np.nanmin(lls)))
    for f in sorted(glob.glob(f"results/std/ctree2/{sub}/LG_s*.log")):
        if "Total wall-clock" not in open(f).read(): continue
        tf = f[:-4] + ".treefile"; fz = f"results/ctree/{sub}/mafft/none/LG.treefile"
        rows.append(dict(sub=sub, analysis="concat_LG_standard_" + os.path.basename(f)[3:-4], n_trees=1,
                         nRF_fast_std=nrf(clades(tf), clades(fz)), logL_std=logl(f[:-4] + ".iqtree"), logL_fast=logl(fz[:-9] + ".iqtree")))
    for c in [0, 10, 50]:
        s_, fz = f"results/std/astral/{sub}/MFP_c{c}.tre", f"results/astral/{sub}/mafft/none/MFP.tre"
        if os.path.exists(s_) and os.path.getsize(s_):
            rows.append(dict(sub=sub, analysis=f"astral_MFP_std_c{c}", n_trees=1, nRF_fast_std=nrf(clades(s_), clades(fz))))
S = pd.DataFrame(rows); S.to_csv(f"{OUT}/species_trees.tsv", sep="\t", index=False)
with open(f"{OUT}/summary.txt", "w") as fh:
    fh.write(f"gene trees compared: {len(G)}\n")
    if len(G):
        fh.write(f"nRF fast vs std gene trees: mean {G.nRF_fast_std.mean():.3f}, median {G.nRF_fast_std.median():.3f}, identical {np.mean(G.nRF_fast_std==0):.3f}\n")
        fh.write(f"dlogL std-fast: median {G.dlogL.median():.2f}, frac std better by >0.1: {np.mean(G.dlogL>0.1):.3f}, frac fast better by >0.1: {np.mean(G.dlogL<-0.1):.3f}\n")
        fh.write(f"UFBoot: mean {G.ufb_mean.mean():.1f}; mean frac branches <50: {G.ufb_lt50.mean():.3f}; <95: {G.ufb_lt95.mean():.3f}\n")
        fh.write(G.groupby(G['sub'].str.rsplit('-r', n=1).str[0])[["nRF_fast_std", "ufb_mean", "ufb_lt50", "ufb_lt95"]].mean().round(3).to_string() + "\n")
    fh.write(S.to_string() + "\n")
print(open(f"{OUT}/summary.txt").read())
