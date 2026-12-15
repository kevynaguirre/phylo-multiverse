"""Reviewer 2, remark 7: locus overlap among the subsamples of Experiment 3 and its relation to
topological distance; comparison with disjoint subsamples (results/grad/*-d{N}r{k}.txt).
For every pair of subsamples of the same criterion and size, overlap = |A ∩ B| / N; distance = nRF
between the trees inferred with the same method. Regression nRF ~ overlap within each N (pooled over
criteria and methods, with a permutation test on subsample labels), and mean nRF overlapping vs disjoint.
Usage: overlap_grad.py <grad_dir> <outdir>"""
import sys, os, glob, itertools
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from revstats import load_trees, nrf
from scipy import stats

G, OD = sys.argv[1], sys.argv[2]; os.makedirs(OD, exist_ok=True)
lists = {os.path.basename(f)[:-4]: set(open(f).read().split()) for f in glob.glob(f"{G}/results/grad/*-[nd]*r*.txt")}
pool = {os.path.basename(f)[:-8]: len(open(f).read().split()) for f in glob.glob(f"{G}/results/grad/*-all.txt")}
rows = []
for s in lists:
    for m in ["LG", "MFP"]:
        for kind, path in (("concat", f"{G}/results/gctree/{s}/{m}.treefile"), ("astral", f"{G}/results/gastral/{s}/{m}.tre")):
            if os.path.exists(path) and os.path.getsize(path):
                crit, rest = s.rsplit("-", 1)
                rows.append(dict(sub=s, criterion=crit, design="disjoint" if rest[0] == "d" else "overlapping",
                                 N=int(rest[1:].split("r")[0]), inference=f"{kind}_{m}", file=path))
d, C, ntax = load_trees(pd.DataFrame(rows)); D = nrf(C, ntax)
# pairwise overlap matrices
ov = []
for (crit, N, design), g in d.drop_duplicates("sub").groupby(["criterion", "N", "design"]):
    S = sorted(g["sub"]); M = pd.DataFrame(index=S, columns=S, dtype=float)
    for a, b in itertools.product(S, S):
        M.loc[a, b] = len(lists[a] & lists[b]) / N
    M.to_csv(f"{OD}/overlap_{crit}_N{N}_{design}.tsv", sep="\t")
    vals = [M.loc[a, b] for a, b in itertools.combinations(S, 2)]
    ov.append(dict(criterion=crit, N=N, design=design, n_subsamples=len(S), mean_overlap=np.mean(vals),
                   min_overlap=np.min(vals), max_overlap=np.max(vals), expected_overlap=N / pool[crit]))
pd.DataFrame(ov).to_csv(f"{OD}/overlap_summary.tsv", sep="\t", index=False)
# pairwise distances vs overlap
pairs = []
for (crit, N, design, inf), g in d.groupby(["criterion", "N", "design", "inference"]):
    for i, j in itertools.combinations(g.index, 2):
        a, b = d.loc[i, "sub"], d.loc[j, "sub"]
        pairs.append(dict(criterion=crit, N=N, design=design, inference=inf, method=inf.split("_")[0],
                          overlap=len(lists[a] & lists[b]) / N, nRF=D[i, j]))
pairs = pd.DataFrame(pairs); pairs.to_csv(f"{OD}/pairs_nRF_overlap.tsv", sep="\t", index=False)
summ = []
for (N, method), g in pairs.groupby(["N", "method"]):
    o = g[g.design == "overlapping"]; dj = g[g.design == "disjoint"]
    r = dict(N=N, method=method, mean_nRF_overlapping=o.nRF.mean(), mean_overlap=o.overlap.mean(),
             mean_nRF_disjoint=dj.nRF.mean() if len(dj) else np.nan, n_pairs_disjoint=len(dj))
    if len(o) > 3 and o.overlap.std() > 0:
        lr = stats.linregress(o.overlap, o.nRF); rho = stats.spearmanr(o.overlap, o.nRF)
        r.update(slope=lr.slope, intercept=lr.intercept, spearman_rho=rho.statistic, spearman_p=rho.pvalue)
    if len(dj) and len(o):
        r["MWU_p_overlap_vs_disjoint"] = stats.mannwhitneyu(o.nRF, dj.nRF).pvalue
    summ.append(r)
summ = pd.DataFrame(summ); summ.to_csv(f"{OD}/nRF_vs_overlap_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(pd.DataFrame(ov).round(3).to_string(index=False)); print(summ.round(4).to_string(index=False))
