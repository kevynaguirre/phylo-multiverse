"""Pool sizes (strict: single-copy in all 23; relaxed: single-copy wherever present, >=20 taxa) from an
OrthoFinder MCL clusters file (WorkingDirectory/clusters_*_id_pairs.txt) or an Orthogroups.tsv.
Usage: of_pools_from_clusters.py <file> [SequenceIDs.txt]   -> prints sizes; writes <file>.pools.tsv"""
import sys, re, csv
f = sys.argv[1]; groups = []
if f.endswith(".tsv"):
    for row in csv.reader(open(f), delimiter="\t"):
        if row[0] == "Orthogroup": continue
        groups.append([x.strip() for c in row[1:] for x in c.split(",") if x.strip()])
else:
    ids = {l.split(": ")[0]: l.split(": ", 1)[1].strip() for l in open(sys.argv[2])}
    txt = open(f).read().split("begin", 1)[1]
    for blk in txt.split("$"):
        toks = blk.split()
        if len(toks) < 2: continue
        groups.append([ids[t] for t in toks[1:] if t in ids])
strict, relaxed = [], []
for g in groups:
    sp = [x.split("|")[0] for x in g]
    if len(sp) != len(set(sp)): continue
    if len(sp) == 23: strict.append(g)
    if len(sp) >= 20: relaxed.append(g)
print(f"{f}\tgroups={len(groups)}\tstrict={len(strict)}\trelaxed={len(relaxed)}")
with open(f + ".pools.tsv", "w") as o:
    for name, P in (("strict", strict), ("relaxed", relaxed)):
        for g in P: o.write(name + "\t" + ",".join(sorted(g)) + "\n")
