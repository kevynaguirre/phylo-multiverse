import re, sys, json
from docx import Document
txt=open('/tmp/fin/ms.txt').read().split('\n')
# build char stream from numbered lines
stream=[]; lines=[]
for l in txt:
    m=re.match(r'^\s{0,2}(\d+)\s{2,}(.*\S)',l)
    if not m: continue
    n=int(m.group(1)); t=m.group(2)
    if lines and not (lines[-1][0] < n <= lines[-1][0]+3): continue
    t=re.sub(r'\s+',' ',t)
    lines.append((n,t))
S=''; pos=[]
def norm(s): return re.sub(r'[^A-Za-z0-9]','',s).lower()
for n,t in lines:
    k=norm(t); S+=k; pos+= [n]*len(k)
def find(snip, start=0):
    k=norm(snip)
    i=S.find(k,start)
    return (pos[i], pos[i+len(k)-1], i) if i>=0 else None
if __name__=='__main__':
    d=Document('/tmp/fin/ms.docx'); segs=[]
    body=d.element.body
    from docx.text.paragraph import Paragraph
    for p in body.iter('{http://schemas.openxmlformats.org/wordprocessingml/2006/main}p'):
        P=Paragraph(p,d); cur=''
        for r in P.runs:
            hl=r._r.find('.//{http://schemas.openxmlformats.org/wordprocessingml/2006/main}highlight')
            if hl is not None: cur+=r.text
            else:
                if len(cur.strip())>15: segs.append(cur)
                cur=''
        if len(cur.strip())>15: segs.append(cur)
    last=0; out=[]
    for i,s in enumerate(segs):
        a=find(s[:60] if len(s)>60 else s, 0); b=find(s[-60:],0)
        out.append((i, a[0] if a else None, b[1] if b else None, s[:90].replace('\n',' ')))
    for o in out: print(*o, sep=' | ')
