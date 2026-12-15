import sys; sys.path.insert(0,'/tmp/fin'); sys.path.insert(0,'/mnt/project-files/multiverso/revision/scripts')
from loc import find, norm
from line_anchors import A
from docx import Document
from docx.text.paragraph import Paragraph
W='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
d=Document('/tmp/fin/ms.docx'); segs=[]
for p in d.element.body.iter(W+'p'):
    cur=''
    for r in Paragraph(p,d).runs:
        if r._r.find('.//'+W+'highlight') is not None: cur+=r.text
        else:
            if cur.strip(): segs.append(cur)
            cur=''
    if cur.strip(): segs.append(cur)
def lines(s,e):
    a=find(s)
    if a is None: return None
    if e is None:
        seg=[g for g in segs if norm(s) in norm(g)]
        e=seg[0][-50:] if seg else s
    b=find(e,a[2])
    return (a[0], b[1] if b else a[1])
def fmt(r):
    return f"Line {r[0]}" if r[0]==r[1] else f"Lines {r[0]}–{r[1]}"
if __name__=='__main__':
    for k,L in A.items():
        for lab,s,e in L: print(k,lab,lines(s,e))
