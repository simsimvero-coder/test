import re, html
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
exec(open('supp_data.py').read())
def runs(par, s, size, bold=False, italic=False):
    s=s.replace("<br>","\n")
    for tok in re.split(r"(<b>|</b>|<i>|</i>|<sup>|</sup>|<sub>|</sub>|\^[a-d]\^)", s):
        if not tok: continue
        if tok=="<b>": bold=True; continue
        if tok=="</b>": bold=False; continue
        if tok=="<i>": italic=True; continue
        if tok=="</i>": italic=False; continue
        if tok in("<sup>","<sub>"): runs.mode=tok; continue
        if tok in("</sup>","</sub>"): runs.mode=None; continue
        txt=tok[1] if re.fullmatch(r"\^[a-d]\^",tok) else html.unescape(re.sub("<[^>]+>","",tok))
        r=par.add_run(txt); r.font.size=Pt(size); r.bold=bold; r.italic=italic; r.font.name="Arial"
        if re.fullmatch(r"\^[a-d]\^",tok) or getattr(runs,"mode",None)=="<sup>": r.font.superscript=True
        if getattr(runs,"mode",None)=="<sub>": r.font.subscript=True
runs.mode=None
def border(cell, **kw):
    tcPr=cell._tc.get_or_add_tcPr(); b=tcPr.find(qn("w:tcBorders"))
    if b is None: b=OxmlElement("w:tcBorders"); tcPr.append(b)
    for edge,sz in kw.items():
        e=OxmlElement(f"w:{edge}"); e.set(qn("w:val"),"single"); e.set(qn("w:sz"),str(sz)); e.set(qn("w:color"),"000000"); b.append(e)
def tight(p, before=0, after=0):
    pf=p.paragraph_format; pf.space_before=Pt(before); pf.space_after=Pt(after); pf.line_spacing=1.0
doc=Document()
st=doc.styles["Normal"]; st.font.name="Arial"; st.font.size=Pt(9)
for k,(title,head,rows,foot) in enumerate(TABLES):
    sec=doc.sections[-1] if k==0 else doc.add_section()
    wide=len(head)>6 or "centre-years with fewer than 10 versus" in title
    if wide: sec.orientation=WD_ORIENT.LANDSCAPE; sec.page_width, sec.page_height = Cm(29.7), Cm(21.0)
    else: sec.orientation=WD_ORIENT.PORTRAIT; sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
    for m in ("left_margin","right_margin","top_margin","bottom_margin"): setattr(sec,m,Cm(1.8))
    p=doc.add_paragraph(); runs(p,title,10); tight(p,0,4)
    n=len(head); t=doc.add_table(rows=0, cols=n); t.autofit=True
    sz=8 if wide else 8.5
    r=t.add_row()
    for i,h in enumerate(head):
        c=r.cells[i]; pp=c.paragraphs[0]; runs(pp,html.escape(h),sz,bold=True); tight(pp,1,1)
        pp.alignment=WD_ALIGN_PARAGRAPH.LEFT if i==0 else WD_ALIGN_PARAGRAPH.CENTER
        border(c, top=12, bottom=8)
    trh=r._tr.get_or_add_trPr(); e=OxmlElement("w:tblHeader"); trh.append(e)
    body=[]
    for row in rows:
        r=t.add_row(); body.append(r)
        if isinstance(row,str):
            m=r.cells[0].merge(r.cells[-1]); pp=m.paragraphs[0]; runs(pp,html.escape(row),sz,bold=True); tight(pp,3,1)
        else:
            for i,x in enumerate(row):
                pp=r.cells[i].paragraphs[0]; txt=x.strip() if i==0 else x
                runs(pp,html.escape(txt),sz); tight(pp,1,1)
                if i==0 and x.startswith("  "): pp.paragraph_format.left_indent=Cm(0.4)
                pp.alignment=WD_ALIGN_PARAGRAPH.LEFT if i==0 else WD_ALIGN_PARAGRAPH.CENTER
    for c in body[-1].cells: border(c, bottom=12)
    tw=(29.7 if wide else 21.0)-3.6
    wt=[(2.2 if wide else 2.6) if i==0 else (0.85 if h.startswith("p ") else 0.55 if (h=="p" or h=="%" or h.startswith("Missing")) else (1.25 if "OR" in h else 1.0)) for i,h in enumerate(head)]
    ws=[tw*x/sum(wt) for x in wt]
    t.autofit=False
    for i,col in enumerate(t.columns): col.width=Cm(ws[i])
    for row in t.rows:
        for i,c in enumerate(row.cells): c.width=Cm(ws[i])
    p=doc.add_paragraph(); runs(p,html.escape(foot),7.5); tight(p,4,0)
doc.save("Tables_paper2.docx"); print(len(TABLES))
