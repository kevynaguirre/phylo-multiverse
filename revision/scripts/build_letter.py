"""Build the response letter (editor note + Reviewer 2) as docx.
usage: python3 build_letter.py out.docx"""
import json, re, sys
from docx import Document
from docx.shared import Pt
D = '/mnt/project-files/multiverso/revision/text_drafts/'
md = open(D + 'response_R2_v2.md').read()
fill = {}
for f in ['pending_resp67.json', 'pending_resp8.json']:
    fill.update(json.load(open(D + f)))
for k, v in fill.items():
    md = md.replace('⟦%s⟧' % k, v)
rem = [l.strip() for l in open(D + 'reviewer2_remarks.txt') if l.strip()]
for i, r in enumerate(rem, 1):
    md = md.replace('[R%d]' % i, '> ' + re.sub(r'^\d+\.\s*', '', r))
assert '⟦' not in md and not re.search(r'\[R\d\]', md), 'unfilled'
editor = open(D + 'editor_note.md').read()
doc = Document()
st = doc.styles['Normal']; st.font.name = 'Times New Roman'; st.font.size = Pt(11)
def add_md(text):
    for block in text.split('\n\n'):
        b = block.strip()
        if not b: continue
        if b.startswith('## '): doc.add_heading(b[3:], level=1); continue
        if b.startswith('### '): doc.add_heading(b[4:], level=2); continue
        if b.startswith('> '):
            p = doc.add_paragraph(); r = p.add_run(b[2:]); r.italic = True
            p.paragraph_format.left_indent = Pt(18); continue
        p = doc.add_paragraph()
        for part in re.split(r'(\*\*[^*]+\*\*)', b):
            if part.startswith('**'): p.add_run(part[2:-2]).bold = True
            else: p.add_run(part)
add_md(editor)
doc.add_page_break()
add_md(md)
doc.save(sys.argv[1]); print('saved', sys.argv[1])
