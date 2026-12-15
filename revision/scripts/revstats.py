"""Shared statistics for the reviewer-2 revision (distance-based variance partitioning).

Notation (n trees, symmetric distance matrix D):
  A = -1/2 D∘D,  G = J A J with J = I - 11'/n          (Gower centring)
  SST = tr(G) = (1/n) Σ_{i<j} d_ij²
  For a design with hat matrix H (projection on the column space of the model matrix X),
  SS_model = tr(H G H) = tr(H G); sequential SS of a term = tr((H_k - H_{k-1}) G).
  For a single grouping g: SS_within = Σ_g (1/n_g) Σ_{i<j in g} d_ij²  (Anderson 2001).
"""
import itertools, glob, os
import numpy as np, pandas as pd, dendropy

OUT = "Lsta"


def load_trees(df, filecol="file"):
    """df rows -> list of clade sets (outgroup-excluding side of each non-trivial bipartition)."""
    tns = dendropy.TaxonNamespace(); keep, trees = [], []
    for i, r in df.iterrows():
        s = open(r[filecol]).read().strip()
        if not s:
            continue
        trees.append(dendropy.Tree.get(data=s.split("\n")[0], schema="newick", taxon_namespace=tns,
                                       preserve_underscores=True)); keep.append(i)
    taxa = sorted(t.label for t in tns); ntax = len(taxa)
    C = []
    for tr in trees:
        tr.encode_bipartitions(); out = set()
        for b in tr.bipartition_encoding:
            side = frozenset(t.label for t in b.leafset_taxa(tns))
            if OUT in side:
                side = frozenset(taxa) - side
            if 1 < len(side) < ntax - 1:
                out.add(side)
        C.append(out)
    return df.loc[keep].reset_index(drop=True), C, ntax


def nrf(C, ntax):
    n = len(C); D = np.zeros((n, n)); m = 2 * (ntax - 3)
    for i, j in itertools.combinations(range(n), 2):
        D[i, j] = D[j, i] = len(C[i] ^ C[j]) / m
    return D


def bipartition_matrix(C):
    allc = sorted({c for cs in C for c in cs}, key=lambda c: sorted(c))
    B = np.array([[1.0 if c in cs else 0.0 for c in allc] for cs in C])
    return B, allc


def gower(D):
    n = len(D); J = np.eye(n) - 1.0 / n
    return J @ (-0.5 * D ** 2) @ J


def eigen_report(D):
    ev = np.linalg.eigvalsh(gower(D))[::-1]
    tol = 1e-10 * abs(ev).max()
    pos, neg = ev[ev > tol], ev[ev < -tol]
    return dict(n_pos=len(pos), n_neg=len(neg), sum_pos=pos.sum(), sum_neg=neg.sum(),
                neg_over_pos=abs(neg.sum()) / pos.sum() if len(pos) else np.nan,
                largest_neg_over_largest_pos=(abs(neg.min()) / pos.max()) if len(neg) else 0.0)


def lingoes(D):
    """Lingoes correction: d* = sqrt(d² + 2c) off-diagonal, c = |most negative eigenvalue|."""
    ev = np.linalg.eigvalsh(gower(D)); c = max(0.0, -ev.min())
    Dc = np.sqrt(D ** 2 + 2 * c); np.fill_diagonal(Dc, 0)
    return Dc


def dummies(labels):
    labels = pd.Series(labels).astype(str).values
    lv = sorted(set(labels))
    return np.column_stack([(labels == l).astype(float) for l in lv])


def hat(X):
    return X @ np.linalg.pinv(X)


def seq_projectors(df, terms):
    """terms: list of (name, list_of_columns) — each term is the full interaction of its columns.
    Returns list of (name, M_k = H_k - H_{k-1}, df_k) for sequential (type I) sums of squares."""
    n = len(df); X = np.ones((n, 1)); Hprev = hat(X); rk_prev = 1; out = []
    for name, cols in terms:
        lab = df[cols].astype(str).agg(":".join, axis=1)
        X = np.column_stack([X, dummies(lab)]); H = hat(X)
        rk = np.linalg.matrix_rank(X)
        out.append((name, H - Hprev, rk - rk_prev)); Hprev, rk_prev = H, rk
    out.append(("Residual", np.eye(n) - Hprev, n - rk_prev))
    return out


def ss_terms(G, proj):
    return np.array([np.sum(M * G) for _, M, _ in proj])


def ss_within(D2, groups):
    """D2 = squared distances; groups = array of labels. Σ_g (1/n_g) Σ_{i<j in g} d²."""
    s = 0.0
    for g in np.unique(groups):
        ix = np.where(groups == g)[0]
        s += D2[np.ix_(ix, ix)].sum() / 2 / len(ix)
    return s


def sst(D2):
    return D2.sum() / 2 / len(D2)


def exp1_df():
    R = "/home/user/exp1/results"; rows = []
    for f in glob.glob(f"{R}/ctree/*/*/*/*.treefile"):
        o, a, t, m = f.split("/")[-4:]; rows.append(dict(orthology=o, aligner=a, trimming=t, inference="concat_" + m[:-9], file=f))
    for f in glob.glob(f"{R}/astral/*/*/*/*.tre"):
        o, a, t, m = f.split("/")[-4:]; rows.append(dict(orthology=o, aligner=a, trimming=t, inference="astral_" + m[:-4], file=f))
    return pd.DataFrame(rows).sort_values(["orthology", "aligner", "trimming", "inference"]).reset_index(drop=True)


def exp2_df(reps):
    R = "/home/user/multiverso/results"; rows = []
    for f in glob.glob(f"{R}/ctree/*-r*/mafft/*/*.treefile"):
        s, a, t, m = f.split("/")[-4:]; rows.append(dict(sub=s, trimming=t, inference="concat_" + m[:-9], file=f))
    for f in glob.glob(f"{R}/astral/*-r*/mafft/*/*.tre"):
        s, a, t, m = f.split("/")[-4:]; rows.append(dict(sub=s, trimming=t, inference="astral_" + m[:-4], file=f))
    d = pd.DataFrame(rows)
    d["orthology"] = d["sub"].str.replace(r"-r\d+$", "", regex=True)
    d["replicate"] = d["sub"].str.extract(r"-r(\d+)$")[0].astype(int)
    d = d[d.replicate.isin(reps) & d.trimming.isin(["none", "clipkit"])]
    excl = [x for x in os.environ.get("EXCL_INF", "").split(",") if x]
    d = d[~d.inference.isin(excl)]
    return d.sort_values(["orthology", "replicate", "trimming", "inference"]).reset_index(drop=True)


def exp3_df():
    R = "/home/user/grad/results"; rows = []
    for f in glob.glob(f"{R}/gctree/*-n*/*.treefile"):
        s, m = f.split("/")[-2:]; rows.append(dict(sub=s, inference="concat_" + m[:-9], file=f))
    for f in glob.glob(f"{R}/gastral/*-n*/*.tre"):
        s, m = f.split("/")[-2:]; rows.append(dict(sub=s, inference="astral_" + m[:-4], file=f))
    d = pd.DataFrame(rows)
    d["orthology"] = d["sub"].str.replace(r"-n\d+r\d+$", "", regex=True)
    d["N"] = d["sub"].str.extract(r"-n(\d+)r")[0].astype(int)
    return d.sort_values(["N", "orthology", "sub", "inference"]).reset_index(drop=True)




def exp1new_df():
    """Experiment 1 repeated with the new OrthoFinder pools (seed-42 samples = r0); BUSCO sample unchanged."""
    d = exp1_df(); d = d[d.orthology == "busco"]
    R = "/home/user/multiverso/results"; rows = []
    for o in ["of_strict", "of_relaxed"]:
        for f in glob.glob(f"{R}/ctree/{o}-r0/*/*/*.treefile"):
            a, t, m = f.split("/")[-3:]; rows.append(dict(orthology=o, aligner=a, trimming=t, inference="concat_" + m[:-9], file=f))
        for f in glob.glob(f"{R}/astral/{o}-r0/*/*/*.tre"):
            a, t, m = f.split("/")[-3:]; rows.append(dict(orthology=o, aligner=a, trimming=t, inference="astral_" + m[:-4], file=f))
    return pd.concat([d, pd.DataFrame(rows)]).sort_values(["orthology", "aligner", "trimming", "inference"]).reset_index(drop=True)
