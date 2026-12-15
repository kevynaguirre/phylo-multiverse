import os, subprocess, glob
os.chdir("/home/user/grad")
for st in ["of_strict","of_relaxed","busco"]:
    allloci=open(f"results/grad/{st}-all.txt").read().split()
    for gm in ["LG","MFP"]:
        trees=open(f"results/gastral/{st}-all/{gm}.trees").read().strip().split("\n")
        assert len(trees)==len(allloci)
        d=dict(zip(allloci,trees))
        for f in sorted(glob.glob(f"results/grad/{st}-d*.txt")):
            sub=os.path.basename(f)[:-4]; out=f"results/dastral/{sub}/{gm}.tre"
            if os.path.exists(out) and os.path.getsize(out)>0: continue
            os.makedirs(os.path.dirname(out),exist_ok=True)
            tmp=out.replace(".tre",".trees")
            open(tmp,"w").write("\n".join(d[l] for l in open(f).read().split() if ';' in d[l])+"\n")
            subprocess.run(f"astral4 -i {tmp} -o {out} -t 1 > /dev/null 2>&1",shell=True)
            print(sub,gm,flush=True)
