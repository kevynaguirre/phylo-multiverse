"""Collapse gene-tree branches with UFBoot below a threshold (support labels 'SH-aLRT/UFBoot').
Usage: collapse_gt.py <threshold> <out.trees> <tree1> [tree2 ...]   (threshold 0 = no collapsing)"""
import sys, os, dendropy
thr, out, files = float(sys.argv[1]), sys.argv[2], sys.argv[3:]
os.makedirs(os.path.dirname(out), exist_ok=True)
with open(out, "w") as fh:
    for f in files:
        if not os.path.exists(f) or not os.path.getsize(f):
            continue
        t = dendropy.Tree.get(path=f, schema="newick", preserve_underscores=True)
        for nd in list(t.postorder_internal_node_iter()):
            if nd.parent_node is None or not nd.label:
                continue
            ufb = float(nd.label.split("/")[-1])
            if ufb < thr:
                nd.edge.collapse()
            else:
                nd.label = None
        for nd in t.postorder_internal_node_iter():
            nd.label = None
        fh.write(t.as_string(schema="newick", suppress_rooting=True).strip() + "\n")
