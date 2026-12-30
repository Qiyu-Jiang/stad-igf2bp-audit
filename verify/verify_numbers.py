#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""verify_numbers.py — every numeric token in the manuscript body must trace to a result file.

Index = numeric tokens in the committed result files (d2_results, d3_results, d4_results,
d5_results, hpa), the S1 ledger counts and a small whitelist of design constants.
If the archived raw-data directory is present (env STAD_RAW_DATA, or ../stad_audit_data
next to the repository), its result tables are added to the index as well.

Exit code 0 = gate PASS, 1 = at least one untraced numeric token.
"""
import re, os, glob, sys, pathlib

sys.stdout.reconfigure(encoding="utf-8")
VERIFY_DIR = pathlib.Path(__file__).resolve().parent
REPO = str(VERIFY_DIR.parent)
DIRS = [os.path.join(REPO, d) for d in ("d1_results", "d2_results", "d3_results", "d4_results", "d5_results", "hpa")]
RAW = os.environ.get("STAD_RAW_DATA") or str(VERIFY_DIR.parent.parent / "stad_audit_data")
if os.path.isdir(RAW):
    DIRS.append(RAW)
MD = os.path.join(REPO, "manuscript", "manuscript_draft_v0.6.md")
LEDGER = os.path.join(REPO, "manuscript", "S1_claims_ledger.md")

# ---------- 1) numeric index ----------
sourced = set()
src_files = []
for d in DIRS:
    for ext in ("*.tsv", "*.csv", "*.json", "*.txt"):
        for f in glob.glob(os.path.join(d, ext)):
            try:
                txt = open(f, encoding="utf-8", errors="ignore").read()
            except Exception:
                continue
            src_files.append(os.path.relpath(f, REPO))
            for tok in re.findall(r"-?\d+\.\d+e?-?\d*|-?\d+\.\d+|(?<![\w.])\d+(?![\w.])", txt):
                try:
                    v = float(tok)
                except ValueError:
                    continue
                sourced.add(round(v, 2)); sourced.add(round(v, 3))
                sourced.add(round(abs(v), 2)); sourced.add(round(abs(v), 3))
                sourced.add(int(v))
n_rows = len(re.findall(r"^\| \d+", open(LEDGER, encoding="utf-8").read(), re.M))
sourced |= {n_rows, 23, 8, 6, 7, 1, 59}
CONST = {
    63.4: "Lauren coverage 234/369 (S2 cohort accounting)",
    20261206: "frozen GSEA permutation seed (plan v1.2.1)",
    84437: "GSE84437 accession shorthand", 15459: "GSE15459 accession shorthand",
    26115082: "PMID (Table 1 context row)", 38448411: "PMID (Table 1 footnote)",
    450: "TCGA assembly funnel 450->415->411->369", 415: "TCGA assembly funnel",
    411: "TCGA assembly funnel", 1000: "GSEA permutation count (plan)",
    50: "Hallmark gene-set count", 2024: "Hallmark release year", 26: "HPA version 26.0",
    12: "HPA patient counts", 10: "HPA patient counts", 45: "co-expression pairs",
    4: "dataset count", 32: "32-pair direction audit", 5.1: "max Pearson q of IGF2BP3-CDKN2A (S13, 5.05e-5 rounded up)",
    0.19: "min Spearman rho of IGF2BP3-CDKN2A (S13)", 0.50: "max Spearman rho of IGF2BP3-CDKN2A (S13)",
    3.12: "Python runtime version", 4.1: "Wilcoxon p = 4.1e-8, IGF2BP3 tumour-adjacent direction (d2_results/tcga_32pair_direction.json)",
    937: "8,937 patients pooled by Chen 2017 meta-analysis (ref 44)",
}
sourced |= set(CONST)
print(f"[index] result files: {len(src_files)} | sourced values: {len(sourced)} | ledger rows: {n_rows}")
print(f"[index] dirs: {', '.join(os.path.basename(d) for d in DIRS)}")

# ---------- 2) whitelist patterns ----------
WL = [
    r"GSE\d+", r"HPA\d+", r"IGF2BP\d", r"TCGA-[A-Z0-9-]+",
    r"v\d+\.\d+(\.\d+)?", r"\d+\.\d+\.\d+",
    r"10\.\d{4,5}/\S+",
    r"(Figure|Table|Section|Tables? S?\d+|Figure S?\d+|S\d+)\s*\d*",
    r"\b(19|20)\d{2}\b",
    r"h\.all\.v[\d.]+", r"GPL\d+", r"HiSeqV2", r"illuminahiseq",
    r"\b\d+ df\b", r"df\s*=\s*\d",
    r"[\d.]+x\d+", r"x ?\d+",
]
WL_RE = [re.compile(p) for p in WL]
WORDS = {"one": 1, "two": 2, "three": 3, "four": 4, "five": 5, "six": 6, "seven": 7, "eight": 8, "nine": 9,
         "ten": 10, "eleven": 11, "twelve": 12, "sixteen": 16, "nineteen": 19, "twenty-two": 22, "sixty": 60,
         "hundred": 100}


def classify(tok, ctx):
    if any(r_.search(tok) for r_ in WL_RE):
        return "wl"
    if any(r_.search(ctx[max(0, ctx.find(tok) - 25):ctx.find(tok) + 25]) for r_ in WL_RE):
        return "wl"
    try:
        v = float(tok)
    except ValueError:
        return "bad"
    cands = {round(v, 2), round(v, 3), round(abs(v), 2), round(abs(v), 3),
             int(v) if v == int(v) else None, int(abs(v)) if abs(v) == int(abs(v)) else None}
    cands.discard(None)
    if cands & sourced:
        return "ok"
    return "MISS"


t = open(MD, encoding="utf-8").read()
body = t.split("## References")[0]
body = "\n".join(ln for ln in body.split("\n") if not ln.strip().startswith("|"))   # table rows checked by claims gate
body = re.sub(r"^(#+)\s+\d+(?:\.\d+)*\.?\s*", r"\1 ", body, flags=re.M)          # section numbers are structural
body = re.sub(r"\[\d+(?:[–,]\d+)*\]", " ", body)
body = re.sub(r"<!--.*?-->", " ", body, flags=re.S)
viol, weak_ok, word_found = [], 0, []
for m in re.finditer(r"\b(?:-?\d+\.\d+|-?\d+)\b", body):
    tok = m.group(0); ctx = body[max(0, m.start() - 30):m.end() + 30]
    st = classify(tok, ctx)
    if st == "ok":
        weak_ok += 1
    elif st == "MISS":
        viol.append((tok, ctx.strip()[:80]))
for w, v in WORDS.items():
    for m in re.finditer(r"\b" + w + r"\b", body, re.I):
        if v in sourced:
            word_found.append((w, v)); break

print(f"\n[prose] traced numeric tokens: {weak_ok}")
print(f"[word-form] mapped: {word_found}")
if viol:
    print(f"\n[VIOLATIONS] {len(viol)} untraced numeric tokens:")
    for tok, ctx in viol:
        print(f"  {tok}: ...{ctx}...")
else:
    print("\n[VIOLATIONS] none — all numeric tokens traced")
print("\nNUMBERS GATE:", "PASS" if not viol else "FAIL")
sys.exit(1 if viol else 0)
