"""Reviewer 2, remark 3: phylogenetic informativeness of the loci of each orthology criterion.
Uses the untrimmed MAFFT alignments and LG+G4 gene trees of the Experiment 2 subsamples (random,
disjoint samples of each pool). Writes per-locus and per-criterion summaries + Kruskal-Wallis tests.
Usage: pool_characteristics.py <results_dir> <reference_tree.nwk> <outdir>"""
import sys, os, glob, itertools
import numpy as np, pandas as pd, dendropy
from scipy import stats

R, REF, OD = sys.argv[1:4]; os.makedirs(OD, exist_ok=True)
AA = "ACDEFGHIKLMNPQRSTVWY"


def read_fasta(p):
    d, k = {}, None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"): k = l[1:].split()[0]; d[k] = []
        elif k: d[k].append(l)
    return {k: "".join(v).upper() for k, v in d.items()}


tns = dendropy.TaxonNamespace()
ref = dendropy.Tree.get(path=REF, schema="newick", taxon_namespace=tns, preserve_underscores=True)
ref.encode_bipartitions()


def aln_stats(s):
    taxa = sorted(s); M = np.array([list(s[t]) for t in taxa]); n, L = M.shape
    isres = np.isin(M, list(AA))
    var = pi = 0
    for j in range(L):
        col = M[isres[:, j], j]
        if len(col) < 2: continue
        u, c = np.unique(col, return_counts=True)
        if len(u) > 1: var += 1
        if (c >= 2).sum() >= 2: pi += 1
    # uncorrected p-distance over sites where both have residues
    pds = []
    for a, b in itertools.combinations(range(n), 2):
        m = isres[a] & isres[b]
        if m.sum(): pds.append((M[a, m] != M[b, m]).mean())
    # RCV (Phillips & Penny 2003): sum over states and taxa of |c_ij - mean_j| / (n * mean length)
    cnt = np.array([[np.sum(M[i] == x) for x in AA] for i in range(n)], float)
    lens = cnt.sum(1); rcv = np.abs(cnt - cnt.mean(0)).sum() / (n * lens.mean())
    return dict(n_taxa=n, aln_length=L, missing_frac=1 - isres.mean(), pct_variable=100 * var / L,
                pct_parsimony_informative=100 * pi / L, n_parsimony_informative=pi, mean_p_distance=np.mean(pds), RCV=rcv), M, taxa, isres


def tree_stats(tf, s_mat):
    t = dendropy.Tree.get(path=tf, schema="newick", taxon_namespace=tns, preserve_underscores=True)
    tl = sum(e.length or 0 for e in t.postorder_edge_iter())
    internal = sum(e.length or 0 for e in t.postorder_edge_iter() if e.head_node.is_internal() and e.tail_node is not None)
    # discordance with the reference (complete-pool) tree on the shared taxa
    labs = {x.taxon.label for x in t.leaf_node_iter()}
    r = ref.extract_tree_with_taxa_labels(labs); r.encode_bipartitions()
    t2 = dendropy.Tree(t); t2.encode_bipartitions()
    rf = dendropy.calculate.treecompare.symmetric_difference(r, t2) / (2 * (len(labs) - 3))
    # saturation: slope of p-distance on patristic distance (Philippe et al. 1994)
    pdm = t.phylogenetic_distance_matrix(); pat, pdist = [], []
    M, taxa, isres = s_mat
    ix = {x: i for i, x in enumerate(taxa)}
    for a, b in itertools.combinations([x.taxon for x in t.leaf_node_iter()], 2):
        i, j = ix[a.label], ix[b.label]; m = isres[i] & isres[j]
        if m.sum():
            pat.append(pdm(a, b)); pdist.append((M[i, m] != M[j, m]).mean())
    slope = stats.linregress(pat, pdist).slope if len(pat) > 2 else np.nan
    return dict(tree_length=tl, treeness=internal / tl if tl else np.nan, nRF_to_reference=rf, saturation_slope=slope)


rows = []
for sub in sorted(glob.glob(f"{R}/aln/*-r*")):
    s = os.path.basename(sub)
    if "pilot" in s: continue
    crit = s.rsplit("-", 1)[0]
    for f in sorted(glob.glob(f"{sub}/mafft/*.fa")):
        loc = os.path.basename(f)[:-3]
        st, M, taxa, isres = aln_stats(read_fasta(f))
        tf = f"{R}/gt/{s}/mafft/none/LG/{loc}.treefile"
        if os.path.exists(tf) and os.path.getsize(tf):
            st.update(tree_stats(tf, (M, taxa, isres)))
        rows.append(dict(criterion=crit, subsample=s, locus=loc, **st))
df = pd.DataFrame(rows); df.to_csv(f"{OD}/locus_characteristics.tsv", sep="\t", index=False)
metrics = [c for c in df.columns if c not in ("criterion", "subsample", "locus")]
summ = []
for m in metrics:
    g = [x[m].dropna().values for _, x in df.groupby("criterion")]
    H, p = stats.kruskal(*g)
    r = dict(metric=m, KW_H=H, p=p)
    for c, x in df.groupby("criterion"):
        r[f"{c}_median"] = x[m].median(); r[f"{c}_IQR"] = f"{x[m].quantile(.25):.3g}-{x[m].quantile(.75):.3g}"
    summ.append(r)
summ = pd.DataFrame(summ); summ.to_csv(f"{OD}/criterion_summary.tsv", sep="\t", index=False)
sub = df.groupby(["criterion", "subsample"])[metrics].mean().reset_index()
sub.to_csv(f"{OD}/subsample_means.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(df.groupby("criterion").size()); print(summ.round(4).to_string(index=False))
