import glob, os, itertools, dendropy, pandas as pd
OUTG="Lsta"; os.makedirs("/home/user/rev_out/fullpool", exist_ok=True)
def cl(p):
    t=dendropy.Tree.get(path=p,schema="newick",preserve_underscores=True); taxa=frozenset(x.taxon.label for x in t.leaf_node_iter()); t.encode_bipartitions(); cs=set()
    for b in t.bipartition_encoding:
        s=frozenset(x.label for x in b.leafset_taxa(t.taxon_namespace))
        if OUTG in s: s=taxa-s
        if 1<len(s)<len(taxa)-1: cs.add(s)
    return cs, len(taxa)
T={}
for st in ["of_strict","of_relaxed","busco"]:
    for m in ["LG","MFP"]:
        for kind,f in (("concat",f"results/gctree/{st}-all/{m}.treefile"),("astral",f"results/gastral/{st}-all/{m}.tre")):
            ok = os.path.exists(f) and os.path.getsize(f) and (kind=="astral" or "Total wall-clock" in open(f[:-9]+".log").read())
            if ok: T[(st,kind,m)]=cl(f)
ref=T[("of_strict","concat","LG")][0]
rows=[dict(criterion=k[0],method=k[1],model=k[2],identical_to_strict_concat_LG=v[0]==ref) for k,v in T.items()]
pd.DataFrame(rows).to_csv("/home/user/rev_out/fullpool/full_trees.tsv",sep="\t",index=False)
keys=list(T); M=pd.DataFrame([[len(T[a][0]^T[b][0])/(2*(T[a][1]-3)) for b in keys] for a in keys],index=["/".join(k) for k in keys],columns=["/".join(k) for k in keys])
M.to_csv("/home/user/rev_out/fullpool/full_nRF.tsv",sep="\t")
print(pd.DataFrame(rows).to_string()); print("all identical:", all(r["identical_to_strict_concat_LG"] for r in rows), len(rows))
