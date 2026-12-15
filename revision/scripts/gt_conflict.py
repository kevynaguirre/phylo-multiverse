"""Remark 6: are gene-tree conflicts with the species tree well supported? Standard-search gene trees (UFBoot) vs the
complete-pool concatenated tree (of_strict-all LG), pruned to shared taxa."""
import glob, os
import numpy as np, pandas as pd, dendropy
os.chdir("/home/user/multiverso"); OUTG = "Lsta"
ref_t = dendropy.Tree.get(path="/home/user/grad/results/gctree/of_strict-all/LG.treefile", schema="newick", preserve_underscores=True)
def splits(t, taxa):
    out = {}
    for nd in t.postorder_internal_node_iter():
        if nd.parent_node is None: continue
        s = frozenset(l.taxon.label for l in nd.leaf_iter()) & taxa
        ref = OUTG if OUTG in taxa else sorted(taxa)[0]
        if ref in s: s = taxa - s
        if 1 < len(s) < len(taxa) - 1: out[s] = nd.label
    return out
rows = []
for f in glob.glob("results/std/gt/*-r[012]/MFP/*.treefile"):
    if not os.path.getsize(f): continue
    t = dendropy.Tree.get(path=f, schema="newick", preserve_underscores=True)
    taxa = frozenset(l.taxon.label for l in t.leaf_node_iter())
    r = ref_t.extract_tree_with_taxa_labels(labels=taxa)
    rs = set(splits(r, taxa)); gs = splits(t, taxa)
    for s, lab in gs.items():
        ufb = float(lab.split("/")[-1]) if lab and "/" in lab else np.nan
        rows.append(dict(locus=os.path.basename(f), sub=f.split("/")[3], concordant=s in rs, ufb=ufb))
D = pd.DataFrame(rows)
D["class"] = pd.cut(D.ufb, [-1, 49.99, 94.99, 101], labels=["<50", "50-94", ">=95"])
T = D.groupby(["concordant", "class"], observed=False).size().unstack()
T["n"] = T.sum(1)
print(T); print("discordant branches with UFBoot>=95: %.3f of discordant" % (D[~D.concordant].ufb >= 95).mean())
print("concordant branches with UFBoot>=95: %.3f" % (D[D.concordant].ufb >= 95).mean())
print("fraction of all gene-tree branches discordant: %.3f" % (~D.concordant).mean())
per = D.groupby(["sub", "locus"]).apply(lambda g: ((~g.concordant) & (g.ufb >= 95)).sum(), include_groups=False)
print("loci with >=1 strongly supported conflicting branch: %.3f (n=%d)" % ((per > 0).mean(), len(per)))
D.to_csv("/home/user/rev_out/std/gene_tree_branches.tsv", sep="\t", index=False)
T.to_csv("/home/user/rev_out/std/gene_tree_conflict_summary.tsv", sep="\t")
