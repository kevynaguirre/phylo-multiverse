"""Build the response letter (editor note + Reviewer 2) as docx in the MDPI
'Comments N / Response N' format, with manuscript line numbers inline.
Tokens «key» or «k1,k2» in response_R2_v4.md become (Lines a–b) / (Lines a–b and c–d).
usage: python3 build_letter.py out.docx lines.json   (lines.json: key -> [a, b])"""
import json, re, sys
from docx import Document
from docx.shared import Pt
D = '/mnt/project-files/multiverso/revision/text_drafts/'
md = open(D + 'response_R2_v4.md').read()
LN = json.load(open(sys.argv[2]))
def rng(k):
    a, b = LN[k]
    return (a, b)
def tok(m):
    rs = []
    for a, b in sorted({rng(k.strip()) for k in m.group(1).split(',')}):
        if rs and a <= rs[-1][1] + 1: rs[-1] = (rs[-1][0], max(b, rs[-1][1]))
        else: rs.append((a, b))
    parts = [f'{a}' if a == b else f'{a}–{b}' for a, b in rs]
    word = 'Line' if len(rs) == 1 and rs[0][0] == rs[0][1] else 'Lines'
    return f'({word} ' + (parts[0] if len(parts) == 1 else ', '.join(parts[:-1]) + ' and ' + parts[-1]) + ')'
md = re.sub(r'«([^»]+)»', tok, md)
assert '«' not in md
rem = [re.sub(r'^\d+\.\s*', '', l.strip()) for l in open(D + 'reviewer2_remarks.txt') if l.strip()]
parts = re.split(r'^### Remark (\d+)\s*$', md, flags=re.M)
intro = parts[0].replace('## Response to Reviewer 2', '').strip()
resp = {int(parts[i]): parts[i + 1] for i in range(1, len(parts), 2)}
doc = Document()
st = doc.styles['Normal']; st.font.name = 'Palatino Linotype'; st.font.size = Pt(10)
def para(text, bold_prefix=None):
    p = doc.add_paragraph()
    if bold_prefix: p.add_run(bold_prefix).bold = True
    p.add_run(text)
    return p
def blocks(t): return [b.strip() for b in t.split('\n\n') if b.strip()]
for b in blocks(open(D + 'editor_note.md').read()):
    if b.startswith('## '): doc.add_heading(b[3:], level=1)
    elif b.startswith('**'):
        m = re.match(r'\*\*(.+?)\*\*\s*(.*)', b, re.S); para(m.group(2), bold_prefix=m.group(1) + ' ')
    else: para(b)
doc.add_page_break()
doc.add_heading('Response to Reviewer 2', level=1)
for b in blocks(intro): para(b)
for i in range(1, 9):
    para(rem[i - 1], bold_prefix=f'Comments {i}: ')
    for j, b in enumerate(blocks(resp[i])):
        if j == 0: para(re.sub(r'^Response \d+:\s*', '', b), bold_prefix=f'Response {i}: ')
        else: para(b)
    doc.add_paragraph()
doc.save(sys.argv[1]); print('saved', sys.argv[1])
open(sys.argv[1].replace('.docx', '_paste.txt'), 'w').write('\n\n'.join(p.text for p in doc.paragraphs if p.text.strip()))
