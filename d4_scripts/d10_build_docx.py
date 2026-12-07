# -*- coding: utf-8 -*-
"""Build the MDPI submission .docx from manuscript_draft_v0.3.md.
- A4, 2.0 cm margins, Times New Roman 10pt body, continuous line numbers (w:lnNumType)
- Pipe tables -> real tables (Table Grid), figure legends kept, figures embedded at end (16.5 cm)
- References from references_final.md (numbered list)
- Declarations back-matter scaffolding
"""
import os, re, json, sys
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

REPO = r"C:\Users\Administrator\Desktop\stad-igf2bp-audit"
MD = os.path.join(REPO, "manuscript", "manuscript_draft_v0.3.md")
REFS = os.path.join(REPO, "manuscript", "references_final.md")
FIG = os.path.join(REPO, "manuscript", "figures")
OUT = os.path.join(REPO, "manuscript", "STAD_IGF2BP_Genes_submission_v1.0.docx")

BODY_PT = 10
FONT = "Times New Roman"

doc = Document()
# page setup: A4, 2.0cm margins
sec = doc.sections[0]
sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
for a in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
    setattr(sec, a, Cm(2.0))
# continuous line numbers
ln = OxmlElement("w:lnNumType")
ln.set(qn("w:countBy"), "1"); ln.set(qn("w:restart"), "continuous"); ln.set(qn("w:distance"), "360")
sec._sectPr.append(ln)
# footer page numbers
fp = sec.footer.paragraphs[0]
fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
run = fp.add_run()
for el, txt in (("begin", None), ("instrText", "PAGE"), ("separate", None), ("end", None)):
    if txt is None:
        fe = OxmlElement("w:fldChar"); fe.set(qn("w:fldCharType"), el)
    else:
        fe = OxmlElement("w:instrText"); fe.set(qn("xml:space"), "preserve"); fe.text = " PAGE "
    run._r.append(fe)
# default style
st = doc.styles["Normal"]
st.font.name = FONT; st.font.size = Pt(BODY_PT)
st.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
st.paragraph_format.space_after = Pt(6)

def add_md_runs(p, text, size=BODY_PT):
    """Parse inline markdown: **bold**, *italic*, `code`(plain) -> runs."""
    import re as _re
    token = _re.compile(r"(\*\*.+?\*\*|\*[^*]+?\*|`[^`]+?`)")
    pos = 0
    for m in token.finditer(text):
        if m.start() > pos:
            r = p.add_run(text[pos:m.start()])
            r.font.name = FONT; r.font.size = Pt(size)
            r.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
        seg = m.group(0)
        r = p.add_run(seg.strip("`*"))
        r.font.name = FONT; r.font.size = Pt(size)
        r.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
        if seg.startswith("**"): r.bold = True
        elif seg.startswith("*"): r.italic = True
        # `code` -> plain (reviewer: monospace residue removed)
        pos = m.end()
    if pos < len(text):
        r = p.add_run(text[pos:])
        r.font.name = FONT; r.font.size = Pt(size)
        r.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
    return p

def para(text="", bold=False, italic=False, size=BODY_PT, align=None, style=None, space_after=6):
    p = doc.add_paragraph(style=style)
    r = p.add_run(text)
    r.font.name = FONT; r.font.size = Pt(size); r.bold = bold; r.italic = italic
    r.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
    if align: p.alignment = align
    p.paragraph_format.space_after = Pt(space_after)
    return p

def heading(text, level):
    sizes = {1: 13, 2: 11.5, 3: 10.5}
    p = doc.add_paragraph()
    r = p.add_run(text)
    r.font.name = FONT; r.font.size = Pt(sizes.get(level, 10.5)); r.bold = True
    r.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
    p.paragraph_format.space_before = Pt(10); p.paragraph_format.space_after = Pt(4)
    # keep-with-next
    kn = OxmlElement("w:keepNext"); p._p.get_or_add_pPr().append(kn)
    return p

def add_table(rows):
    ncol = max(len(r) for r in rows)
    t = doc.add_table(rows=len(rows), cols=ncol)
    t.style = "Table Grid"; t.alignment = WD_TABLE_ALIGNMENT.CENTER
    for i, row in enumerate(rows):
        for j in range(ncol):
            cell = t.cell(i, j)
            cell.text = ""
            p = cell.paragraphs[0]
            p.text = ""
            add_md_runs(p, row[j] if j < len(row) else "", size=8)
            if i == 0:
                for rr_ in p.runs: rr_.bold = True
    return t

def md_table(cell):
    # strip inline md (**, *) for docx plain text
    s = cell.replace("**", "").replace("*", "")
    return s

# ---------- parse manuscript ----------
lines = open(MD, encoding="utf-8").read().splitlines()
i = 0
in_tables = False
tables_done = set()
while i < len(lines):
    ln_ = lines[i]
    if ln_.startswith("# ") and "Robustness Audit" in ln_:
        para(ln_[2:].strip(), bold=True, size=13, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=4)
    elif ln_.startswith("**Working draft") or ln_.startswith("Target journal:") or ln_.startswith("Preregistration:"):
        pass  # internal markers: skip in submission (falls through to i += 1)
    elif ln_.startswith("**[Author/affiliation placeholders"):
        para("Authors: [full names]^1,2; Corresponding author: [name, email, ORCID]", size=9)
        para("Affiliations: 1 [department, institution, city, country]; 2 [department, institution, city, country]", size=9)
    elif ln_.startswith("## "):
        t = ln_[3:].strip()
        if t.startswith("[To be completed"):  # skip internal section
            while i + 1 < len(lines) and not lines[i+1].startswith("## "):
                i += 1
        elif t == "Figure legends":
            # figure legends + embedded figures
            para("Figure legends", bold=True, size=11.5, space_after=4)
            i += 1
            figs = []
            while i < len(lines) and not lines[i].startswith("## "):
                l2 = lines[i].strip()
                if l2.startswith("- **Figure"):
                    figs.append(l2[2:].strip())
                i += 1
            i -= 1
            figno = 0
            for cap in figs:
                figno += 1
                fpath = os.path.join(FIG, f"Figure{figno}.png")
                if os.path.exists(fpath):
                    pp = doc.add_paragraph(); pp.alignment = WD_ALIGN_PARAGRAPH.CENTER
                    rr = pp.add_run(); rr.add_picture(fpath, width=Cm(16.5))
                cap_txt = cap.replace("**", "")
                para(cap_txt, size=9, space_after=10)
            continue_flag = True
        elif t == "References":
            # from references_final
            para("References", bold=True, size=11.5, space_after=4)
            refs = open(REFS, encoding="utf-8").read()
            for rm in re.finditer(r"^(\d+)\.\s+(.+)$", refs, re.M):
                num, body = rm.group(1), rm.group(2)
                body_clean = re.sub(r"\s*\*?—.*?(?=—|$)", "", body) if False else body
                body_clean = body_clean.replace("**", "").replace("*", "")
                p = doc.add_paragraph()
                r1_ = p.add_run(f"{num}. "); r1_.bold = True
                r1_.font.name = FONT; r1_.font.size = Pt(8.5)
                r2_ = p.add_run(body_clean)
                r2_.font.name = FONT; r2_.font.size = Pt(8.5)
                r2_.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
                p.paragraph_format.space_after = Pt(3)
            # declarations after references
            para("Declarations", bold=True, size=11.5, space_after=4)
            decl = [
                ("Author Contributions (CRediT)", "[to be completed by the authors: Conceptualization, Methodology, Software, Validation, Formal analysis, Investigation, Data curation, Writing—original draft, Writing—review and editing, Visualization, Supervision, Funding acquisition]"),
                ("Funding", "[to be completed]"),
                ("Institutional Review Board Statement", "Not applicable — this study used only publicly available, de-identified data from TCGA, GEO-deposited cohorts and the Human Protein Atlas."),
                ("Informed Consent Statement", "Not applicable — publicly available de-identified data."),
                ("Data Availability Statement", "All analysis code, the frozen analysis plan and result files are publicly available at https://github.com/Qiyu-Jiang/stad-igf2bp-audit. The preregistration is archived at OSF (https://osf.io/x8rn3; embargo to be released at submission). Expression data: UCSC Xena cohort TCGA.STAD.sampleMap/HiSeqV2; GEO series GSE84437, GSE62254, GSE15459, GSE84433. Protein data: Human Protein Atlas version 26.0."),
                ("Acknowledgments", "[to be completed]"),
                ("Conflicts of Interest", "The authors declare no conflicts of interest."),
                ("AI-Assistance Disclosure", "[to be completed per journal policy; the analysis was executed and audited under a preregistered plan with human verification of every headline number — see Section 2.11.]"),
            ]
            for k, v in decl:
                p = doc.add_paragraph()
                r1_ = p.add_run(k + ": "); r1_.bold = True
                r1_.font.name = FONT; r1_.font.size = Pt(9)
                r2_ = p.add_run(v); r2_.font.name = FONT; r2_.font.size = Pt(9)
                p.paragraph_format.space_after = Pt(4)
        elif t == "Supplementary materials (S1–S14 + audit-specific attachments)":
            # keep the list, retitled
            para("Supplementary Materials", bold=True, size=11.5, space_after=4)
        else:
            heading(t, 2)
    elif ln_.startswith("### "):
        heading(ln_[4:].strip(), 3)
    elif ln_.startswith("| ") and i + 1 < len(lines) and set(lines[i+1].replace("|", "").replace("-", "").strip()) <= {""} | set("-: "):
        # table block
        rows = []
        while i < len(lines) and lines[i].startswith("|"):
            cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
            if not all(set(c) <= set("-: ") for c in cells):  # skip separator row
                rows.append([md_table(c) for c in cells])
            i += 1
        i -= 1
        add_table(rows)
        para("", space_after=6)
    elif ln_.startswith("- "):
        p = doc.add_paragraph(style="List Bullet")
        r = p.add_run(ln_[2:].strip().replace("**", ""))
        r.font.name = FONT; r.font.size = Pt(BODY_PT)
        r.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
    elif ln_.startswith("**Abstract"):
        continue  # handled via '## Abstract' heading
    elif ln_.strip() == "---" or ln_.strip() == "":
        pass
    else:
        txt = ln_.strip()
        if txt.startswith("**") and txt.endswith("**") and txt.count("**") == 2:
            para(txt.strip("*"), bold=True, size=10)
        else:
            p = doc.add_paragraph()
            add_md_runs(p, txt)
            p.paragraph_format.space_after = Pt(6)

    i += 1

# ---------- References + Declarations (MDPI back matter; Declarations before References) ----------
para("Declarations", bold=True, size=11.5, space_after=4)
decl = [
    ("Author Contributions (CRediT)", "[to be completed by the authors: Conceptualization, Methodology, Software, Validation, Formal analysis, Investigation, Data curation, Writing—original draft, Writing—review and editing, Visualization, Supervision, Funding acquisition]"),
    ("Funding", "[to be completed]"),
    ("Institutional Review Board Statement", "Not applicable — this study used only publicly available, de-identified data from TCGA, GEO-deposited cohorts and the Human Protein Atlas."),
    ("Informed Consent Statement", "Not applicable — publicly available de-identified data."),
    ("Data Availability Statement", "All analysis code, the frozen analysis plan and result files are publicly available at https://github.com/Qiyu-Jiang/stad-igf2bp-audit. The preregistration is archived at OSF (https://osf.io/x8rn3; embargo to be released at submission). Expression data: UCSC Xena cohort TCGA.STAD.sampleMap/HiSeqV2; GEO series GSE84437, GSE62254, GSE15459, GSE84433. Protein data: Human Protein Atlas version 26.0."),
    ("Acknowledgments", "[to be completed]"),
    ("Conflicts of Interest", "The authors declare no conflicts of interest."),
    ("AI-Assistance Disclosure", "[to be completed per journal policy; the analysis was executed and audited under a preregistered plan with independent human verification of every headline number — see Section 2.11.]"),
]
for k, v in decl:
    p = doc.add_paragraph()
    r1_ = p.add_run(k + ": "); r1_.bold = True
    r1_.font.name = FONT; r1_.font.size = Pt(9)
    r2_ = p.add_run(v); r2_.font.name = FONT; r2_.font.size = Pt(9)
    p.paragraph_format.space_after = Pt(4)
para("References", bold=True, size=11.5, space_after=4)
refs = open(REFS, encoding="utf-8").read()
for rm in re.finditer(r"^(\d+)\.\s+(.+)$", refs, re.M):
    num, body = rm.group(1), rm.group(2)
    p = doc.add_paragraph()
    r1_ = p.add_run(num + ". "); r1_.bold = True
    r1_.font.name = FONT; r1_.font.size = Pt(8.5)
    add_md_runs(p, body, size=8.5)
    p.paragraph_format.space_after = Pt(3)

doc.save(OUT)
print("saved:", OUT, os.path.getsize(OUT)//1024, "KB")
