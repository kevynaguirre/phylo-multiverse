"""Reviewer 2, remark 5: decomposition of clade presence/absence into analytical, sampling and
interaction components, and DSI under alternative weightings of the analytical scenarios.
For each clade, y_i = 1 if tree i contains it. Sequential sums of squares of y on the same nested
design as the topological analysis (balanced, so the decomposition is order-independent).
Usage: dsi_decomp.py <exp1|exp2> <outdir> [reps a-b]"""
import sys, os
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from revstats import *

exp, OD = sys.argv[1], sys.argv[2]; os.makedirs(OD, exist_ok=True)
if exp in ("exp1", "exp1new"):
    d = exp1_df() if exp == "exp1" else exp1new_df()
    F4 = ["orthology", "aligner", "trimming", "inference"]
    terms = [(f, [f]) for f in F4] + [("orthology x inference", ["orthology", "inference"])]
    groups = {"orthology": "data (orthology criterion)", "aligner": "analytical", "trimming": "analytical",
              "inference": "analytical", "orthology x inference": "interaction"}
else:
    a, b = map(int, sys.argv[3].split("-")); d = exp2_df(list(range(a, b + 1)))
    terms = [("orthology", ["orthology"]), ("subsample(orthology)", ["sub"]), ("trimming", ["trimming"]),
             ("inference", ["inference"]), ("orthology x inference", ["orthology", "inference"]),
             ("subsample(orthology) x inference", ["sub", "inference"])]
    groups = {"orthology": "sampling", "subsample(orthology)": "sampling", "trimming": "analytical",
              "inference": "analytical", "orthology x inference": "interaction",
              "subsample(orthology) x inference": "interaction"}
d, C, ntax = load_trees(d)
d["method"] = d.inference.str.split("_").str[0]
proj = seq_projectors(d, terms)
allc = {}
for i, cs in enumerate(C):
    for c in cs: allc.setdefault(c, []).append(i)
n = len(C); rows = []
# weights giving each method class (concatenation, ASTRAL) the same total weight
w_class = d.groupby("method").size(); w = d.method.map(lambda m: 0.5 / w_class[m]).values
for c, ix in allc.items():
    y = np.zeros(n); y[ix] = 1; f = y.mean()
    if f < 0.02 or f > 0.98: continue
    yc = y - f; SST = yc @ yc
    r = dict(clade=",".join(sorted(c)), size=len(c), freq=f, DSI=1 - f,
             DSI_method_balanced=1 - (w * y).sum(),
             DSI_concat=1 - y[d.method == "concat"].mean(), DSI_astral=1 - y[d.method == "astral"].mean(),
             DSI_no_C20=1 - y[d.inference != "concat_C20"].mean())
    comp = {}
    for nm, M, k in proj:
        s = yc @ M @ yc / SST; r[f"share_{nm}"] = s
        comp[groups.get(nm, "residual")] = comp.get(groups.get(nm, "residual"), 0) + s
    for g, s in comp.items(): r[f"component_{g}"] = s
    if not exp.startswith("exp1"):
        sub = d.assign(y=y).groupby("sub").y.mean()
        r["SD_freq_among_subsamples"] = sub.std()
        r["n_subsamples_majority_absent"] = int((sub < 0.5).sum())
    rows.append(r)
out = pd.DataFrame(rows).sort_values("freq", ascending=False)
tag = exp if exp in ("exp1", "exp1new") else f"exp2_r{sys.argv[3]}"
out.to_csv(f"{OD}/dsi_decomposition_{tag}.tsv", sep="\t", index=False)
pd.set_option("display.width", 300); pd.set_option("display.max_columns", 40)
print(out.drop(columns="clade").round(3).to_string(index=False))
