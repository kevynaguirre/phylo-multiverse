import glob, os, collections
import pandas as pd
os.makedirs("/home/user/rev_out/of_pools", exist_ok=True)
seq2acc = {}
for f in glob.glob("/home/user/multiverso/data/proteomes/*.fa*"):
    name = None; buf = []
    for line in open(f):
        line = line.strip()
        if line.startswith(">"):
            if name: seq2acc[(name.split("|")[0], "".join(buf).replace("*", ""))] = name
            name = line[1:].split()[0]; buf = []
        else: buf.append(line)
    if name: seq2acc[(name.split("|")[0], "".join(buf).replace("*", ""))] = name
og = pd.read_csv("/home/user/multiverso/data/of_out/Results_Nov21/Orthogroups/Orthogroups.tsv", sep="\t").set_index("Orthogroup")
gene2og = {}
for o, row in og.iterrows():
    for v in row.dropna():
        for g in v.split(", "): gene2og[g] = o
strict = set(open("/home/user/grad/results/grad/of_strict-all.txt").read().split())
relaxed = set(open("/home/user/grad/results/grad/of_relaxed-all.txt").read().split())
rows = []
for crit in ["of_strict", "of_relaxed"]:
    for f in sorted(glob.glob(f"/home/user/exp1/results/loci/{crit}/*.fa")):
        loc = os.path.basename(f)[:-3]; seqs = {}; name = None
        for line in open(f):
            line = line.strip()
            if line.startswith(">"): name = line[1:]; seqs[name] = ""
            else: seqs[name] += line
        ogs = collections.Counter(); unmatched = 0
        for tx, s in seqs.items():
            acc = seq2acc.get((tx, s.replace("-", "").replace("U", "X")))
            if acc is None: acc = seq2acc.get((tx, s.replace("-", "")))
            if acc is None: unmatched += 1; continue
            ogs[gene2og.get(acc, "none")] += 1
        new = ogs.most_common(1)[0][0] if ogs else "none"
        rows.append(dict(exp1_criterion=crit, exp1_locus=loc, n_taxa=len(seqs), n_seqs_unmatched=unmatched,
                         n_final_orthogroups_hit=len(ogs), final_orthogroup=new,
                         in_updated_strict_pool=new in strict, in_updated_relaxed_pool=new in relaxed))
d = pd.DataFrame(rows); d.to_csv("/home/user/rev_out/of_pools/exp1_loci_membership.tsv", sep="\t", index=False)
print(d.groupby("exp1_criterion")[["n_seqs_unmatched", "n_final_orthogroups_hit", "in_updated_strict_pool", "in_updated_relaxed_pool"]].agg(["sum", "max"]))
