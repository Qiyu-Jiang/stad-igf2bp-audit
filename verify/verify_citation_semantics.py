#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""verify_citation_semantics.py — citation-number semantics gate.

For each key claim sentence the citation-number tuple must resolve to the intended
references (same semantics as [@key] resolution). 19 assertions (v0.5) + 2 new for the
v0.6 Table 1 rows (IHC count 2, pharmacogenomic context row). Exit 1 on any failure.
"""
import re, os, sys, pathlib

sys.stdout.reconfigure(encoding="utf-8")
VERIFY_DIR = pathlib.Path(__file__).resolve().parent
REPO = str(VERIFY_DIR.parent)
MD = os.path.join(REPO, "manuscript", "manuscript_draft_v0.6.md")
t = open(MD, encoding="utf-8").read()
body = t.split("## References")[0]

CASES = [
    (r"pro-oncogenic effects.{0,200}?\[([0-9,–\-]+)\] — and one reports tumor suppression through MYC degradation \[(\d+)\]", ("6–12", "13"), "BP1 7 pro + 1 anti"),
    (r"Its six mechanism studies are uniformly pro-oncogenic \[([0-9,–\-]+)\]", ("4,31–35",), "IGF2BP2 6 mechanism studies"),
    (r"nine uniformly pro-oncogenic mechanism studies \[([0-9,–\-]+)\]", ("5,36–43",), "IGF2BP3 9 mechanism studies"),
    (r"residual confounding \[(\d+)\]", ("46",), "Royston dichotomization"),
    (r"positive subgroups \(HR 2\.08\) \[(\d+)\]", ("44",), "Chen meta-analysis"),
    (r"clinicopathological features \[(\d+)\]", ("45",), "Lee IHC series"),
    (r"Hallmark gene sets \(h\.all\.v2024\.1\.Hs\.symbols\.gmt\) \[([0-9,–\-]+)\]", ("26–27",), "Subramanian+Liberzon gene sets"),
    (r"label order that gseapy \[(\d+)\]", ("28",), "gseapy Fang"),
    (r"Human Protein Atlas \[(\d+)\] \(version 26\.0\) \[(\d+)\]", ("29", "30"), "HPA paper + dataset"),
    (r"GSE84437 \[([0-9,–\-]+)\] \(Illumina", ("20–21",), "Cheong + GSE84437 dataset"),
    (r"GSE62254/ACRG \[([0-9,–\-]+)\] \(Affymetrix", ("22–23",), "Cristescu + GSE62254 dataset"),
    (r"GSE15459 \[([0-9,–\-]+)\] \(Affymetrix", ("24–25",), "Ooi + GSE15459 dataset"),
    (r"IGF2BP2 mechanism studies with directional claim \| \*\*6\*\* \| pro-oncogenic \(uniform\) \| \[([0-9,–\-]+)\]", ("4,31–35",), "Table1 BP2 row"),
    (r"IGF2BP3 mechanism studies with directional claim \| \*\*9\*\* \| pro-oncogenic \(uniform\) \|.*?PMID 28399871\) \[(\d+)\]", ("36",), "Table1 BP3 row: Zhou miR-34a"),
    (r"all rows \[([0-9,–\-]+)\] \|", ("5,36–43",), "Table1 BP3 all-rows"),
    (r"IGF2BP3 IHC/clinicopathological \| 2 \| expression-outcome descriptive \| \[(\d+)\]", ("45",), "Table1 IHC row (n=2, v0.6)"),
    (r"IGF2BP3 meta-analysis \| 1 \| prognostic meta \| \[(\d+)\]", ("44",), "Table1 meta row"),
    (r"IGF2BP2 pharmacogenomic study \(context; not a mechanism claim\) \| 1 \| — \| \[(\d+)\]", ("50",), "Table1 pharmacogenomic row (v0.6)"),
    (r"m6A/other-context papers mentioning the family \| 29 \| — \| \[([0-9,–\-]+)\]", ("47–49",), "Table1 context row"),
    (r"polymorphism–outcome study \(PMID 26115082 \[(\d+)\]", ("50",), "Table1 footnote liuPGx"),
]
fails = 0
for pat, expect, label in CASES:
    m = re.search(pat, body, re.S)
    if not m:
        print("FAIL(no match):", label); fails += 1; continue
    got = tuple(m.groups())
    if got != expect:
        print(f"FAIL(mismatch): {label}: got {got} expected {expect}"); fails += 1
print(f"[semantic] {len(CASES)-fails}/{len(CASES)} citation-semantics assertions passed")
print("SEMANTIC GATE:", "PASS" if fails == 0 else "FAIL")
sys.exit(1 if fails else 0)
