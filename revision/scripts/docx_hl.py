"""Edit a .docx with changes highlighted in yellow (Kevin's request for the revised manuscript).
replace(par, old, new): replaces text `old` (may span runs) with `new` highlighted; new='' deletes.
insert_after(par, text): new paragraph after `par`, same style, all text highlighted.
Runs inside complex fields (Zotero citations) are never split: `old` must lie outside fields."""
import copy, re
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
from docx.text.paragraph import Paragraph


def _runs(par):
    return [r for r in par._p.iter(qn("w:r"))]


def _text(r):
    return "".join(t.text or "" for t in r.iter(qn("w:t")))


def _set_text(r, s):
    ts = list(r.iter(qn("w:t")))
    for t in ts[1:]:
        t.getparent().remove(t)
    if not ts:
        t = OxmlElement("w:t"); r.append(t); ts = [t]
    ts[0].text = s; ts[0].set(qn("xml:space"), "preserve")


def _highlight(r):
    rpr = r.find(qn("w:rPr"))
    if rpr is None:
        rpr = OxmlElement("w:rPr"); r.insert(0, rpr)
    for h in rpr.findall(qn("w:highlight")):
        rpr.remove(h)
    h = OxmlElement("w:highlight"); h.set(qn("w:val"), "yellow"); rpr.append(h)


def _split(r, k):
    """split run r at character k; returns (left, right)"""
    s = _text(r); r2 = copy.deepcopy(r)
    _set_text(r, s[:k]); _set_text(r2, s[k:]); r.addnext(r2)
    return r, r2


def para_text(par):
    return "".join(_text(r) for r in _runs(par))


def replace(par, old, new, occurrence=0):
    runs = _runs(par); full = "".join(_text(r) for r in runs)
    starts = [m.start() for m in re.finditer(re.escape(old), full)]
    if len(starts) <= occurrence:
        raise ValueError(f"not found: {old[:60]!r} in {full[:80]!r}")
    a = starts[occurrence]; b = a + len(old)
    # split at a and b
    pos = 0
    for r in list(_runs(par)):
        t = _text(r); L = len(t)
        if pos < a < pos + L:
            _split(r, a - pos); break
        pos += L
    pos = 0
    for r in list(_runs(par)):
        t = _text(r); L = len(t)
        if pos < b < pos + L:
            _split(r, b - pos); break
        pos += L
    pos = 0; inside = []
    for r in _runs(par):
        L = len(_text(r))
        if pos >= a and pos + L <= b and L > 0:
            inside.append(r)
        pos += L
    if old and not inside:
        raise ValueError("span not aligned")
    anchor = inside[0] if inside else None
    if new:
        nr = copy.deepcopy(anchor if anchor is not None else _runs(par)[-1])
        for c in list(nr):
            if c.tag not in (qn("w:rPr"),): nr.remove(c)
        _set_text(nr, new); _highlight(nr)
        (anchor if anchor is not None else _runs(par)[-1]).addprevious(nr) if anchor is not None else _runs(par)[-1].addnext(nr)
    for r in inside:
        r.getparent().remove(r)


def append(par, text):
    """append highlighted text at the end of a paragraph"""
    r = copy.deepcopy([x for x in _runs(par) if _text(x)][-1])
    for c in list(r):
        if c.tag != qn("w:rPr"): r.remove(c)
    _set_text(r, text); _highlight(r)
    last = _runs(par)[-1]; last.addnext(r)


def insert_after(par, text, style_from=None):
    src = style_from if style_from is not None else par
    p = copy.deepcopy(src._p)
    for c in list(p):
        if c.tag != qn("w:pPr"): p.remove(c)
    r = OxmlElement("w:r")
    base = [x for x in _runs(src) if _text(x)]
    if base and base[0].find(qn("w:rPr")) is not None:
        rpr = copy.deepcopy(base[0].find(qn("w:rPr")))
        for tag in ("w:b", "w:i", "w:highlight"):
            for e in rpr.findall(qn(tag)): rpr.remove(e)
        r.append(rpr)
    p.append(r); _set_text(r, text); _highlight(r)
    par._p.addnext(p)
    return Paragraph(p, par._parent)
