"""Remark 7: mean pairwise nRF among disjoint vs overlapping subsamples of the same criterion, per N and method."""
import glob, os, itertools, re
import numpy as np, pandas as pd, dendropy
G = "/home/user/grad/results"; OUT = "/home/user/rev_out/overlap"; OUTG = "Lsta"
def clades(p):
    if not os.path.exists(p) or os.path.getsize(p) == 0: return None
    t = dendropy.Tree.get(data=open(p).read().strip().split("\n")[0], schema="newick", preserve_underscores=True)
    taxa = frozenset(x.taxon.label for x in t.leaf_node_iter()); t.encode_bipartitions(); cs = set()
    for b in t.bipartition_encoding:
        s = frozenset(x.label for x in b.leafset_taxa(t.taxon_namespace))
        if OUTG in s: s = taxa - s
        if 1 < len(s) < len(taxa) - 1: cs.add(s)
    return cs, len(taxa)
def tree(sub, meth, disjoint):
    if meth.startswith("astral"):
        return f"{G}/{'dastral' if disjoint else 'gastral'}/{sub}/{meth.split('_')[1]}.tre"
    return f"{G}/gctree/{sub}/{meth.split('_')[1]}.treefile"
rows = []; pairs = []
for crit in ["of_strict", "of_relaxed", "busco"]:
    for N in [100, 200, 400]:
        for meth in ["astral_LG", "astral_MFP", "concat_LG", "concat_MFP"]:
            for kind, pat in (("overlapping", f"{crit}-n{N}r"), ("disjoint", f"{crit}-d{N}r")):
                if kind == "disjoint" and meth == "concat_MFP" and N > 100: continue
                subs = sorted(os.path.basename(f)[:-4] for f in glob.glob(f"{G}/grad/{pat}*.txt"))
                T = {s: clades(tree(s, meth, kind == "disjoint")) for s in subs}
                T = {s: c for s, c in T.items() if c}
                d = []
                for a, b in itertools.combinations(sorted(T), 2):
                    v = len(T[a][0] ^ T[b][0]) / (2 * (T[a][1] - 3)); d.append(v)
                    la = set(open(f"{G}/grad/{a}.txt").read().split()); lb = set(open(f"{G}/grad/{b}.txt").read().split())
                    pairs.append(dict(criterion=crit, N=N, method=meth, kind=kind, a=a, b=b, shared=len(la & lb), nRF=v))
                rows.append(dict(criterion=crit, N=N, method=meth, kind=kind, n_subsamples=len(T), n_pairs=len(d),
                                 mean_nRF=np.mean(d) if d else np.nan, max_nRF=np.max(d) if d else np.nan))
R = pd.DataFrame(rows); R.to_csv(f"{OUT}/disjoint_vs_overlapping.tsv", sep="\t", index=False)
pd.DataFrame(pairs).to_csv(f"{OUT}/disjoint_pairs.tsv", sep="\t", index=False)
W = R.pivot_table(index=["N", "method"], columns="kind", values="mean_nRF", aggfunc="mean")
print(W.round(4).to_string()); print(R.groupby(["N", "kind"]).n_subsamples.sum())
