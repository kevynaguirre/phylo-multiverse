"""Reviewer 2, round 2 (IJMS ijms-4757930).
Remark 4: nested test of the orthology criterion in Experiment 2 (sqrt nRF) excluding overlapping subsamples.
Remark 3: nested test of the orthology criterion for the presence of each clade.
Both tests are functions of subsample centroids, so they also hold for unequal numbers of subsamples.
Usage: round2_analyses.py <analysis_reps10 dir> <dsi_decomposition_exp2_r0-9.tsv> <outdir>"""
import sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr

P, DSI, OUT = sys.argv[1:4]
NPERM = 999
t = pd.read_csv(f"{P}/trees.tsv", sep="\t")
D2 = pd.read_csv(f"{P}/rf_matrix.tsv", sep="\t", index_col=0).values.astype(float)  # nRF = (sqrt nRF)^2
subs = sorted(t["sub"].unique()); ix = {s: np.where(t["sub"] == s)[0] for s in subs}
m = len(ix[subs[0]]); crit = np.array([s.rsplit("-", 1)[0] for s in subs])
U = np.array([[D2[np.ix_(ix[a], ix[b])].mean() for b in subs] for a in subs])
W = np.diag(U) / 2
C2 = U - W[:, None] - W[None, :]                      # squared distances between subsample centroids
O = pd.read_csv(f"{P}/locus_overlap.tsv", sep="\t", index_col=0).loc[subs, subs].values


def ss(C, g):
    within = sum(C[np.ix_(g == k, g == k)].sum() / 2 / (g == k).sum() for k in np.unique(g))
    return C.sum() / 2 / len(g) - within, within


def nested(C, g, rng):
    a, n = len(np.unique(g)), len(g)
    F = lambda h: (lambda b, w: (b / (a - 1)) / (w / (n - a)))(*ss(C, h))
    F0 = F(g)
    p = (sum(F(rng.permutation(g)) >= F0 - 1e-12 for _ in range(NPERM)) + 1) / (NPERM + 1)
    return F0, p, a - 1, n - a


rows = []
for label, drop in [("all subsamples", []),
                    ("without strict-r0 and relaxed-r0 (29 shared loci)", ["of_strict-r0", "of_relaxed-r0"]),
                    ("without strict-r0", ["of_strict-r0"]), ("without relaxed-r0", ["of_relaxed-r0"]),
                    ("without the first subsample of every criterion", ["of_strict-r0", "of_relaxed-r0", "busco-r0"])]:
    k = np.array([i for i, s in enumerate(subs) if s not in drop]); C, g = C2[np.ix_(k, k)], crit[k]
    F, p, d1, d2 = nested(C, g, np.random.default_rng(1)); b, w = ss(C, g)
    ti = np.concatenate([ix[subs[i]] for i in k]); T = D2[np.ix_(ti, ti)].sum() / 2 / len(ti)
    ov = O[np.ix_(k, k)][g[:, None] != g[None, :]].max()
    rows.append(dict(analysis=label, n_subsamples=len(k), n_trees=len(ti), max_loci_shared_between_criteria=ov,
                     df_orthology=d1, df_subsample=d2, SS_orthology=m * b, SS_subsample=m * w, SS_total=T,
                     R2_orthology=m * b / T, R2_subsample=m * w / T, F=F, p=p))
r = pd.DataFrame(rows); r.to_csv(f"{OUT}/exp2_without_overlapping_subsamples.tsv", sep="\t", index=False)
print(r.round(4).to_string())

key = t.trimming.astype(str) + t.inference
T = {s: {key[i]: i for i in ix[s]} for s in subs}
pr = [(i, j) for i in range(len(subs)) for j in range(i) if crit[i] != crit[j]]
o = np.array([O[i, j] for i, j in pr])
sd = np.array([np.mean([np.sqrt(D2[T[subs[i]][q], T[subs[j]][q]]) for q in T[subs[i]]]) for i, j in pr])
print("29-locus pair", sd[o == 29], "other cross-criterion pairs", sd[o < 29].mean(), "all", sd.mean(), spearmanr(o[o < 29], sd[o < 29]))

f = pd.read_csv(f"{P}/clades_by_subsample.tsv", sep="\t").set_index("clade")[subs]
d = pd.read_csv(DSI, sep="\t"); out = []
for c in d.clade:
    y = f.loc[c].values.astype(float); F, p, _, _ = nested((y[:, None] - y[None, :]) ** 2, crit, np.random.default_rng(1))
    q = d[d.clade == c].iloc[0]
    assert abs(F - (q["share_orthology"] / 2) / (q["share_subsample(orthology)"] / 27)) < 1e-6
    out.append(dict(clade=c, share_orthology=q["share_orthology"], share_subsample=q["share_subsample(orthology)"], F=F, p=p))
e = pd.DataFrame(out); e.to_csv(f"{OUT}/clade_orthology_nested_test.tsv", sep="\t", index=False); print(e.round(3).to_string())
