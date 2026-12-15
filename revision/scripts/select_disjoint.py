"""Reviewer 2 remark 7: disjoint subsamples per size (see bottom). Usage: select_disjoint.py <proteomes> <of_out> <busco_out>"""
"""(orig doc) Locus-number gradient: write every locus of each full orthology pool (results/pool/{set}/) and
subsample lists results/grad/{set}-n{N}r{k}.txt (N in sizes, k = 0..R-1) plus {set}-all.txt.
n50: reuses the 5 disjoint 50-locus subsamples r0..r4 of the replicate experiment (results/loci/{set}-r{k}).
N >= 100: independent draws (overlap allowed) with random.Random(seed + 10000 * N + k).
Usage: select_grad.py <proteomes> <of_out> <busco_out>"""
import sys, os, glob, random, csv, yaml
cfg = yaml.safe_load(open("workflow/config.yaml")); GRAD = yaml.safe_load(open("workflow/config_grad.yaml"))
N, seed, min_occ = cfg["n_loci"], cfg["seed"], cfg["min_occupancy_relaxed"]
prot_dir, of_dir, busco_dir = sys.argv[1:4]
def read_fasta(p):
    d, k = {}, None
    for line in open(p):
        line = line.rstrip()
        if line.startswith(">"):
            k = line[1:].split()[0]; d[k] = []
        elif k: d[k].append(line)
    return {k: "".join(v) for k, v in d.items()}

seqs = {}
for f in glob.glob(f"{prot_dir}/*.fa"):
    seqs.update(read_fasta(f))
taxa = sorted(os.path.basename(f)[:-3] for f in glob.glob(f"{prot_dir}/*.fa"))

pools = {"of_strict": {}, "of_relaxed": {}, "busco": {}}
og_tsv = (glob.glob(f"{of_dir}/**/Orthogroups/Orthogroups.tsv", recursive=True) + glob.glob(f"{of_dir}/**/Orthogroups/MCL_Orthogroups.tsv", recursive=True))[0]
with open(og_tsv) as fh:
    r = csv.reader(fh, delimiter="\t"); header = next(r)
    for row in r:
        og, genes, multi = row[0], {}, False
        for sp, cell in zip(header[1:], row[1:]):
            g = [x.strip() for x in cell.split(",") if x.strip()]
            if len(g) > 1: multi = True
            if len(g) == 1: genes[g[0].split("|")[0]] = g[0]
        if multi: continue
        if len(genes) == len(taxa): pools["of_strict"][og] = genes
        if len(genes) >= min_occ: pools["of_relaxed"][og] = genes
bus = {}
for t in taxa:
    ft = glob.glob(f"{busco_dir}/{t}/run_*/full_table.tsv")[0]
    for line in open(ft):
        if line.startswith("#"): continue
        p = line.rstrip("\n").split("\t")
        if len(p) > 2 and p[1] == "Complete":
            bus.setdefault(p[0], {})[t] = p[2]
pools["busco"] = {b: g for b, g in bus.items() if len(g) >= min_occ}


# Reviewer 2, remark 7: DISJOINT subsamples. For each N, the pool is shuffled once
# (random.Random(seed + 20000 * N)) and cut into consecutive blocks of N loci, so subsamples of the
# same size and criterion share no locus. Up to 5 blocks per size (fewer when the pool is too small).
os.makedirs("results/grad", exist_ok=True)
with open("results/grad/subsamples_disjoint.tsv", "w") as out:
    out.write("subsample\tset\tN\treplicate\tpool_size\n")
    for name, pool in pools.items():
        d = f"results/pool/{name}"; os.makedirs(d, exist_ok=True)
        for l, genes in pool.items():
            p = f"{d}/{l}.fa"
            if not os.path.exists(p):
                with open(p, "w") as f:
                    for t, gid in sorted(genes.items()): f.write(f">{t}\n{seqs[gid].replace('*','').replace('U','X')}\n")
        keys = sorted(pool)
        for n in [100, 200, 400]:
            sh = keys[:]; random.Random(seed + 20000 * n).shuffle(sh)
            for k in range(min(5, len(sh) // n)):
                pick = sorted(sh[k * n:(k + 1) * n]); sid = f"{name}-d{n}r{k}"
                open(f"results/grad/{sid}.txt", "w").write("\n".join(pick) + "\n")
                out.write(f"{sid}\t{name}\t{n}\t{k}\t{len(pool)}\n")
print(open("results/grad/subsamples_disjoint.tsv").read())
