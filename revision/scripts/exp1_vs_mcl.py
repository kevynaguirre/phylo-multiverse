import glob, os
seq2acc = {}
for f in glob.glob("/home/user/multiverso/data/proteomes/*.fa"):
    name=None; buf=[]
    for line in open(f):
        line=line.strip()
        if line.startswith(">"):
            if name: seq2acc[(name.split("|")[0], "".join(buf))]=name
            name=line[1:].split()[0]; buf=[]
        else: buf.append(line)
    if name: seq2acc[(name.split("|")[0], "".join(buf))]=name
mcl = {"strict": set(), "relaxed": set()}
for l in open(glob.glob("/home/user/ofx/runA/proteomes/OrthoFinder/*/WorkingDirectory/clusters_OrthoFinder_I1.2.txt_id_pairs.txt.pools.tsv")[0]):
    k, g = l.rstrip("\n").split("\t"); mcl[k].add(frozenset(g.split(",")))
for crit, key in (("of_strict","strict"),("of_relaxed","relaxed")):
    hit=0; n=0
    for f in glob.glob(f"/home/user/exp1/results/loci/{crit}/*.fa"):
        seqs={}; name=None
        for line in open(f):
            line=line.strip()
            if line.startswith(">"): name=line[1:]; seqs[name]=""
            else: seqs[name]+=line
        accs=frozenset(seq2acc.get((t,s.replace("-","")),"?") for t,s in seqs.items())
        n+=1; hit+= accs in mcl[key]
    print(crit, f"{hit}/{n} Exp1 loci identical (gene membership) to an MCL-stage {key} group; MCL pool size {len(mcl[key])}")
