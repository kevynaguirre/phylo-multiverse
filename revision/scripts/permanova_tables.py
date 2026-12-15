"""Reviewer 2, remark 4: full PERMANOVA/dbRDA tables, eigenvalue diagnostics and robustness to the
distance (nRF, sqrt(nRF), Lingoes-corrected nRF, Euclidean RDA on the binary bipartition matrix).
Usage: permanova_tables.py <exp1|exp2|exp3> <outdir> [reps]   (exp2: replicate indices, e.g. 0-5 or 0-9)"""
import sys, os, glob, itertools
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from revstats import *

exp, OD = sys.argv[1], sys.argv[2]; os.makedirs(OD, exist_ok=True)
rng = np.random.default_rng(1)
P = int(os.environ.get("NPERM", 999))


def perm_strata(d, strata):
    """permutation of tree indices within strata (list of columns); None = free"""
    if not strata:
        return rng.permutation(len(d))
    p = np.arange(len(d))
    for ix in d.groupby(strata).indices.values():
        p[ix] = p[rng.permutation(ix)]
    return p


def perm_units(d, unit, top):
    """permute whole units (e.g. subsamples) among levels of `top` (e.g. orthology); returns new label column"""
    u = d.groupby(unit)[top].first()
    newlab = pd.Series(rng.permutation(u.values), index=u.index)
    return d[unit].map(newlab)


def units_F(D2, o, d, nm, den, dfk, dfd):
    """pseudo-F for orthology (vs subsample(orthology)) or orthology x inference (vs subsample x inference)
    with permuted orthology labels o; balanced design, so SS follow from within-group sums."""
    T = sst(D2); SS = lambda g: T - ss_within(D2, g)
    s_ = d["sub"].astype(str).values; inf = d["inference"].astype(str).values
    so, ss_ = SS(o), SS(s_)
    if nm == "orthology":
        return (so / dfk) / ((ss_ - so) / dfd)
    si = SS(inf); soi = SS(np.char.add(o, inf)) - so - si
    ssi = SS(np.char.add(s_, inf)) - ss_ - si - soi
    return (soi / dfk) / (ssi / dfd)


def table(d, D, terms, tests, label):
    """terms: [(name, cols)]; tests: {name: (denominator_name, permutation_kind, arg)}"""
    G = gower(D); D2 = D ** 2; proj = seq_projectors(d, terms); names = [p[0] for p in proj]
    dfs = np.array([p[2] for p in proj]); SS = ss_terms(G, proj); tot = np.trace(G)
    MS = SS / np.maximum(dfs, 1)
    rows = []
    for k, nm in enumerate(names):
        r = dict(distance=label, term=nm, df=dfs[k], SS=SS[k], MS=MS[k], R2=SS[k] / tot)
        if nm in tests:
            den, kind, arg = tests[nm]; kd = names.index(den)
            F = MS[k] / MS[kd]; cnt = 0
            if kind == "residual":
                Hr = np.eye(len(d)) - sum(M for nn, M, _ in proj if nn not in (nm, "Residual"))  # I - H_reduced
                Gres = Hr @ G @ Hr
            for _ in range(P):
                if kind == "units":       # whole units permuted among levels (balanced: group-sum formulas)
                    o = perm_units(d, arg[0], arg[1]).astype(str).values
                    Fp = units_F(D2, o, d, nm, den, dfs[k], dfs[kd])
                else:                     # permute rows of G within strata (raw data or residuals)
                    Gr = Gres if kind == "residual" else G
                    p = perm_strata(d, arg); Gp = Gr[np.ix_(p, p)]
                    s = np.array([np.sum(M * Gp) for _, M, _ in proj])
                    Fp = (s[k] / dfs[k]) / (s[kd] / dfs[kd])
                cnt += Fp >= F - 1e-12
            r.update(F=F, denominator=den, permutation=f"{kind}:{arg}", p=(cnt + 1) / (P + 1))
        rows.append(r)
    rows.append(dict(distance=label, term="Total", df=len(d) - 1, SS=tot, R2=1.0))
    return pd.DataFrame(rows)


def distances(C, ntax):
    Dn = nrf(C, ntax); B, _ = bipartition_matrix(C)
    Db = np.sqrt(((B[:, None, :] - B[None, :, :]) ** 2).sum(-1))   # Euclidean on binary bipartitions
    return {"nRF": Dn, "sqrt_nRF": np.sqrt(Dn), "nRF_Lingoes": lingoes(Dn), "bipartition_Euclidean": Db}


def run(d, terms, tests, tag):
    d, C, ntax = load_trees(d)
    Ds = distances(C, ntax)
    eig = pd.DataFrame([dict(experiment=tag, distance=k, n_trees=len(d), **eigen_report(v)) for k, v in Ds.items()])
    tabs = pd.concat([table(d, v, terms, tests, k) for k, v in Ds.items()])
    tabs.insert(0, "experiment", tag)
    return eig, tabs


if exp in ("exp1", "exp1new"):
    d = exp1_df() if exp == "exp1" else exp1new_df()
    F4 = ["orthology", "aligner", "trimming", "inference"]
    terms = [(f, [f]) for f in F4] + [(f"{a} x {b}", [a, b]) for a, b in itertools.combinations(F4, 2)]
    tests = {nm: ("Residual", "raw" if " x " not in nm else "residual", None) for nm, _ in terms}
    eig, tabs = run(d, terms, tests, "Exp1" if exp == "exp1" else "Exp1_newpools")
elif exp == "exp2":
    a, b = map(int, sys.argv[3].split("-")); reps = list(range(a, b + 1))
    d = exp2_df(reps)
    terms = [("orthology", ["orthology"]), ("subsample(orthology)", ["sub"]), ("trimming", ["trimming"]),
             ("inference", ["inference"]), ("orthology x inference", ["orthology", "inference"]),
             ("subsample(orthology) x inference", ["sub", "inference"])]
    tests = {"orthology": ("subsample(orthology)", "units", ("sub", "orthology")),
             "subsample(orthology)": ("Residual", "raw", ["orthology", "trimming", "inference"]),
             "trimming": ("Residual", "raw", ["sub", "inference"]),
             "inference": ("subsample(orthology) x inference", "raw", ["sub", "trimming"]),
             "orthology x inference": ("subsample(orthology) x inference", "units", ("sub", "orthology")),
             "subsample(orthology) x inference": ("Residual", "residual", ["trimming"])}
    eig, tabs = run(d, terms, tests, f"Exp2_r{a}-{b}")
elif exp == "exp3":
    d0 = exp3_df(); eigs, tl = [], []
    for N, d in d0.groupby("N"):
        d = d.reset_index(drop=True)
        terms = [("orthology", ["orthology"]), ("subsample(orthology)", ["sub"]), ("inference", ["inference"]),
                 ("orthology x inference", ["orthology", "inference"])]
        tests = {"orthology": ("subsample(orthology)", "units", ("sub", "orthology")),
                 "subsample(orthology)": ("Residual", "raw", ["orthology", "inference"]),
                 "inference": ("Residual", "raw", ["sub"]),
                 "orthology x inference": ("Residual", "units", ("sub", "orthology"))}  # residual = subsample x inference here
        e, t = run(d, terms, tests, f"Exp3_N{N}"); eigs.append(e); tl.append(t)
    eig, tabs = pd.concat(eigs), pd.concat(tl)
elif exp in ("exp1mm", "exp2mm"):
    # remark 3: species-tree method (concatenation vs ASTRAL) and substitution model (LG+G4 vs ModelFinder)
    # as separate crossed factors (C20 excluded because it exists only for concatenation)
    if exp == "exp1mm":
        d = exp1_df(); first = [("orthology", ["orthology"]), ("aligner", ["aligner"]), ("trimming", ["trimming"])]
        strata = ["orthology", "aligner", "trimming"]
    else:
        a, b = map(int, sys.argv[3].split("-")); d = exp2_df(list(range(a, b + 1)))
        first = [("orthology", ["orthology"]), ("subsample(orthology)", ["sub"]), ("trimming", ["trimming"])]
        strata = ["sub", "trimming"]
    d = d[d.inference != "concat_C20"].reset_index(drop=True)
    d["method"] = d.inference.str.split("_").str[0]; d["model"] = d.inference.str.split("_").str[1]
    terms = first + [("method", ["method"]), ("model", ["model"]), ("method x model", ["method", "model"])]
    if exp == "exp2mm":
        terms += [("subsample(orthology) x method", ["sub", "method"]), ("subsample(orthology) x model", ["sub", "model"])]
    tests = {"method": ("Residual", "raw", strata + ["model"]), "model": ("Residual", "raw", strata + ["method"]),
             "method x model": ("Residual", "residual", strata)}
    eig, tabs = run(d, terms, tests, exp)
    # concatenation only: three models including C20
    d2 = (exp1_df() if exp == "exp1mm" else exp2_df(list(range(a, b + 1))))
    d2 = d2[d2.inference.str.startswith("concat")].reset_index(drop=True)
    terms2 = first + [("model (LG, ModelFinder, C20)", ["inference"])]
    e2, t2 = run(d2, terms2, {"model (LG, ModelFinder, C20)": ("Residual", "raw", strata)}, exp + "_concat_only")
    eig, tabs = pd.concat([eig, e2]), pd.concat([tabs, t2])
tag = exp if exp != "exp2" else f"exp2_r{sys.argv[3]}"
if exp == "exp2mm": tag = f"exp2mm_r{sys.argv[3]}"
eig.to_csv(f"{OD}/eigen_{tag}.tsv", sep="\t", index=False)
tabs.to_csv(f"{OD}/permanova_{tag}.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
print(eig.round(4).to_string(index=False)); print(tabs.round(4).to_string(index=False))
