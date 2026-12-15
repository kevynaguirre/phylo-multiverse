"""Reviewer 2, remark 2: (a) confidence intervals for the variance components of Experiment 2 by a
cluster bootstrap over subsamples (subsamples resampled with replacement within each criterion);
(b) power of the nested test of orthology, by simulation: real subsamples are assigned at random to
three pseudo-criteria and a known effect is added as an extra Euclidean dimension, so that squared
distances between trees of different pseudo-criteria increase by delta^2 (sqrt(nRF) metric, which is
Euclidean). Power = proportion of simulations with nested permutation p < 0.05.
Usage: bootstrap_power.py <outdir> <reps a-b> [B] [NSIM]"""
import sys, os
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from revstats import *

OD = sys.argv[1]; os.makedirs(OD, exist_ok=True)
a, b = map(int, sys.argv[2].split("-")); REPS = list(range(a, b + 1))
B = int(sys.argv[3]) if len(sys.argv) > 3 else 2000
NSIM = int(sys.argv[4]) if len(sys.argv) > 4 else 400
rng = np.random.default_rng(7)
d, C, ntax = load_trees(exp2_df(REPS))
Dn = nrf(C, ntax)
subs = sorted(d["sub"].unique()); crit_of = d.groupby("sub").orthology.first()


def components(D2, lab_o, lab_s, lab_i, lab_t):
    T = sst(D2)
    SS = lambda g: T - ss_within(D2, g)
    so, ss_, si, st = SS(lab_o), SS(lab_s), SS(lab_i), SS(lab_t)
    soi = SS(np.char.add(lab_o, lab_i)) - so - si
    ssi = SS(np.char.add(lab_s, lab_i)) - ss_ - si - soi
    return dict(orthology=so / T, subsample_within_orthology=(ss_ - so) / T, inference=si / T, trimming=st / T,
                orthology_x_inference=soi / T, subsample_x_inference=ssi / T)


res = []
for metric, D in (("nRF", Dn), ("sqrt_nRF", np.sqrt(Dn))):
    D2 = D ** 2
    lab = lambda c: d[c].astype(str).values.astype("U64")
    obs = components(D2, lab("orthology"), lab("sub"), lab("inference"), lab("trimming"))
    boots = []
    by_c = {c: [s for s in subs if crit_of[s] == c] for c in sorted(crit_of.unique())}
    for _ in range(B):
        idx, ls, lo = [], [], []
        for c, ss_ in by_c.items():
            for j, s in enumerate(rng.choice(ss_, len(ss_), replace=True)):
                ix = np.where(d["sub"].values == s)[0]; idx += list(ix); ls += [f"{c}-b{j}"] * len(ix); lo += [c] * len(ix)
        idx = np.array(idx)
        boots.append(components(D2[np.ix_(idx, idx)], np.array(lo, "U64"), np.array(ls, "U64"),
                                d.inference.values[idx].astype("U64"), d.trimming.values[idx].astype("U64")))
    boots = pd.DataFrame(boots)
    for k, v in obs.items():
        res.append(dict(metric=metric, component=k, R2=v, CI95_low=boots[k].quantile(0.025), CI95_high=boots[k].quantile(0.975),
                        boot_mean=boots[k].mean()))
ci = pd.DataFrame(res); ci.to_csv(f"{OD}/bootstrap_CI_exp2_r{a}-{b}.tsv", sep="\t", index=False)
print(ci.round(4).to_string(index=False))

# ---------------- power simulation (sqrt nRF; Euclidean) ----------------
D2 = Dn  # (sqrt nRF)^2 = nRF
units = np.array(subs); m = len(d) // len(units)
U = np.zeros((len(units), len(units)))
ui = {s: np.where(d["sub"].values == s)[0] for s in units}
for i, s in enumerate(units):
    for j, t in enumerate(units):
        U[i, j] = D2[np.ix_(ui[s], ui[t])].sum()
Wu = np.diag(U) / 2 / m      # within-subsample SS contribution of each unit


def nested_F(Us, g, a=3):
    """Us: unit-level sums of squared distances; g: group label per unit (equal sizes)."""
    N = len(g) * m; T = Us.sum() / 2 / N
    ssw_o = sum(Us[np.ix_(g == k, g == k)].sum() / 2 / ((g == k).sum() * m) for k in range(a))
    ssw_s = sum(np.diag(Us)) / 2 / m
    SSo, SSs = T - ssw_o, (T - ssw_s) - (T - ssw_o)
    r = len(g) // a
    return (SSo / (a - 1)) / (SSs / (a * (r - 1))), SSo / T


pw = []
deltas = [0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.2]
for r in [3, 6, 10]:
    if 3 * r > len(units): continue
    for delta in deltas:
        hits, r2s = 0, []
        for _ in range(NSIM):
            pick = rng.choice(len(units), 3 * r, replace=False)
            g = np.repeat(np.arange(3), r)
            Us = U[np.ix_(pick, pick)] + (m * m) * delta ** 2 * (g[:, None] != g[None, :])
            F, R2 = nested_F(Us, g); r2s.append(R2)
            cnt = sum(nested_F(Us, rng.permutation(g))[0] >= F for _ in range(199))
            hits += (cnt + 1) / 200 < 0.05
        pw.append(dict(subsamples_per_criterion=r, delta=delta, mean_R2_orthology=np.mean(r2s), power=hits / NSIM))
        print(pw[-1], flush=True)
pw = pd.DataFrame(pw); pw.to_csv(f"{OD}/power_exp2_r{a}-{b}.tsv", sep="\t", index=False)
