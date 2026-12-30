# -*- coding: utf-8 -*-
"""Build the combined Supplementary Materials docx: S1 (claims ledger) + S2–S23 (SI_tables)."""
import os, re
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

REPO = r"C:\Users\Administrator\Desktop\stad\stad-igf2bp-audit"
M = REPO + r"\manuscript"
OUT = os.path.join(M, "STAD_IGF2BP_Genes_Supplementary_S1-S22_v1.0.docx")
FONT = "Times New Roman"

doc = Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
sec.orientation = None
for a in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
    setattr(sec, a, Cm(1.8))
ln = OxmlElement("w:lnNumType")
ln.set(qn("w:countBy"), "1"); ln.set(qn("w:restart"), "continuous")
sec._sectPr.append(ln)
st = doc.styles["Normal"]; st.font.name = FONT; st.font.size = Pt(9)
st.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)

def para(text, bold=False, size=9, space_after=4, align=None):
    p = doc.add_paragraph()
    r = p.add_run(text)
    r.font.name = FONT; r.font.size = Pt(size); r.bold = bold
    r.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
    if align: p.alignment = align
    p.paragraph_format.space_after = Pt(space_after)
    return p

def heading(text, size=10.5):
    p = para(text, bold=True, size=size, space_after=4)
    kn = OxmlElement("w:keepNext"); p._p.get_or_add_pPr().append(kn)

def add_table(rows, font_pt=7):
    ncol = max(len(r) for r in rows)
    t = doc.add_table(rows=len(rows), cols=ncol)
    t.style = "Table Grid"; t.alignment = WD_TABLE_ALIGNMENT.CENTER
    for i, row in enumerate(rows):
        for j in range(ncol):
            cell = t.cell(i, j); cell.text = ""
            p = cell.paragraphs[0]
            r = p.add_run(row[j] if j < len(row) else "")
            r.font.name = FONT; r.font.size = Pt(font_pt)
            r.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
            if i == 0: r.bold = True

def render_md(lines):
    i = 0
    while i < len(lines):
        ln_ = lines[i]
        if ln_.startswith("### "):
            heading(ln_[4:].strip(), size=9.5)
        elif ln_.startswith("## "):
            heading(ln_[3:].strip())
        elif ln_.startswith("# "):
            para(ln_[2:].strip(), bold=True, size=12)
        elif ln_.startswith("```"):
            i += 1
            block = []
            while i < len(lines) and not lines[i].startswith("```"):
                block.append(lines[i]); i += 1
            p = para("\n".join(block[:40]), size=7, space_after=6)
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT
        elif ln_.startswith("| ") and i + 1 < len(lines) and set(lines[i+1].replace("|", "").replace("-", "").strip()) <= set("-: "):
            rows = []
            while i < len(lines) and lines[i].startswith("|"):
                cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not all(set(c) <= set("-: ") for c in cells):
                    rows.append([c.replace("**", "").replace("*", "") for c in cells])
                i += 1
            i -= 1
            fp = 7 if len(rows) > 40 else 7.5
            add_table(rows, fp)
            para("", space_after=6)
        elif ln_.startswith("- "):
            para(ln_[2:].strip().replace("`", ""))
        elif ln_.strip():
            txt = ln_.strip()
            if txt.startswith("**") and txt.endswith("**") and txt.count("**") == 2:
                para(txt.strip("*"), bold=True)
            else:
                para(txt.replace("**", "").replace("`", ""))
        i += 1

para("Supplementary Materials", bold=True, size=13, align=WD_ALIGN_PARAGRAPH.CENTER)
para("Robustness Audit of IGF2BP1/2/3–Overall Survival Associations in Gastric Adenocarcinoma: A Preregistered Reanalysis Across Representation Forms and Three Non-Overlapping Cohorts", bold=True, size=10, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=8)
para("Contents: Table S1 (claims ledger) and Tables S2–S22. Tables S2–S19 were assembled from the frozen result files of the public repository; S20–S21 were executed post review; S22 records dated deviations and corrections (v0.6 package); no result numbers were altered during manuscript preparation.", size=9)

s1 = open(os.path.join(M, "S1_claims_ledger.md"), encoding="utf-8").read().splitlines()
render_md(s1)
para("", space_after=6)
si = open(os.path.join(M, "SI_tables.md"), encoding="utf-8").read().splitlines()
render_md(si)
from datetime import datetime as _dt
cp = doc.core_properties
cp.author = "STAD audit authors"; cp.last_modified_by = "STAD audit authors"
cp.title = "Supplementary Tables S1-S22: IGF2BP1/2/3 gastric cancer robustness audit"
cp.comments = ""
cp.created = _dt(2026, 12, 30, 10, 0, 0); cp.modified = _dt(2026, 12, 30, 10, 0, 0)
cp.revision = 1
doc.save(OUT)
print("saved:", OUT, os.path.getsize(OUT)//1024, "KB")
