#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""verify_summary_claims.py — quantitative summary-sentence gate (v0.6).

The quantitative summary sentences in the manuscript must be recomputable from the
committed supplementary tables / result files.  Checks:
  S13 co-expression (family ranges, two replicated patterns, IGF2BP3-CDKN2A bounds)
  S10 single-gene external sensitivity shifts, S11 zero-OS shifts
  S1 ledger counts and Table 1 row sums (59 total)
Exit 1 on any failure.
"""
import re, os, sys, csv, pathlib
from collections import Counter

sys.stdout.reconfigure(encoding="utf-8")
VERIFY_DIR = pathlib.Path(__file__).resolve().parent
REPO = str(VERIFY_DIR.parent)
MD = os.path.join(REPO, "manuscript", "manuscript_draft_v0.6.md")
SI = os.path.join(REPO, "manuscript", "SI_tables.md")
t = open(MD, encoding="utf-8").read()
si = open(SI, encoding="utf-8").read()
fails = []

# ---------- S13: family & partner pairs ----------
i13 = si.find("S13. Co-expression"); j13 = si.find("S14.", i13)
rows = []
for ln in si[i13:j13].split("\n"):
    c = [x.strip() for x in ln.strip().strip("|").split("|")]
    if len(c) == 10 and c[0] in ("TCGA_369", "GSE84437", "GSE62254", "GSE15459"):
        try:
            rows.append((c[0], c[1], c[2], float(c[4]), float(c[6]), float(c[8]), float(c[9])))
        except Exception:
            pass
assert len(rows) == 180, len(rows)
FAM = {frozenset(("IGF2BP1", "IGF2BP2")), frozenset(("IGF2BP1", "IGF2BP3")), frozenset(("IGF2BP2", "IGF2BP3"))}
fam_rows = [r for r in rows if frozenset((r[1], r[2])) in FAM]
assert len(fam_rows) == 12
fam_max_q = max(max(r[5], r[6]) for r in fam_rows)
fam_r_min = min(r[3] for r in fam_rows); fam_r_max = max(r[3] for r in fam_rows)
fam_rho_min = min(r[4] for r in fam_rows); fam_rho_max = max(r[4] for r in fam_rows)
if not fam_max_q < 3e-4: fails.append(f"family max q {fam_max_q:.3g} not < 3e-4")
if not (round(fam_r_min, 2) >= 0.26 and round(fam_r_max, 2) <= 0.45): fails.append(f"family r range {fam_r_min:.3f}-{fam_r_max:.3f} vs text 0.26-0.45")
if not (round(fam_rho_min, 2) >= 0.21 and round(fam_rho_max, 2) <= 0.44): fails.append(f"family rho {fam_rho_min:.3f}-{fam_rho_max:.3f} vs 0.21-0.44")

# IGF2BP3-CDKN2A bounds (v0.6 sentence)
cd = [r for r in rows if frozenset((r[1], r[2])) == frozenset(("IGF2BP3", "CDKN2A"))]
assert len(cd) == 4
cd_pq = max(r[5] for r in cd); cd_rho_min = min(r[4] for r in cd); cd_rho_max = max(r[4] for r in cd); cd_sq = max(r[6] for r in cd)
print(f"[S13] IGF2BP3-CDKN2A: Pearson r {min(r[3] for r in cd):.2f}-{max(r[3] for r in cd):.2f}, max q {cd_pq:.3g}; "
      f"Spearman {cd_rho_min:.2f}-{cd_rho_max:.2f}, max q {cd_sq:.3g}")
if not (cd_pq <= 5.1e-5 and cd_pq > 5.0e-5): fails.append(f"IGF2BP3-CDKN2A max Pearson q {cd_pq:.3g} vs text 5.1e-5")
if not (round(cd_rho_min, 2), round(cd_rho_max, 2)) == (0.19, 0.50): fails.append(f"IGF2BP3-CDKN2A Spearman range {cd_rho_min:.3f}-{cd_rho_max:.3f} vs text 0.19-0.50")
if not cd_sq < 0.01: fails.append(f"IGF2BP3-CDKN2A max Spearman q {cd_sq:.3g} not < 0.01")
if "Pearson r 0.26–0.49, all q ≤ 5.1 × 10⁻⁵; Spearman ρ 0.19–0.50, all q < 0.01" not in t:
    fails.append("text lacks the v0.6 IGF2BP3-CDKN2A sentence")

# partner pairs: significant (q_P<0.05 AND q_S<0.05) in all four datasets
pairs = {}
for r in rows:
    if frozenset((r[1], r[2])) in FAM: continue
    pairs.setdefault(frozenset((r[1], r[2])), []).append(r)
def sgn_r(x): return 1 if x[3] > 0 else -1
full4 = [k for k, v in pairs.items() if len(v) == 4 and all(x[5] < 0.05 and x[6] < 0.05 for x in v)]
repl4 = [k for k in full4 if len({sgn_r(x) for x in pairs[k]}) == 1]
incons4 = [k for k in full4 if k not in repl4]
if len(repl4) != 1 or repl4[0] != frozenset(("IGF2BP3", "CDKN2A")):
    fails.append(f"partner 4/4 same-direction pairs = {[sorted(k) for k in repl4]}")
if sorted(sorted(k) for k in incons4) != [["FGFR2", "MYC"]]:
    fails.append(f"direction-inconsistent 4/4 pair set = {[sorted(k) for k in incons4]}")
if "FGFR2–MYC" not in t: fails.append("text lacks FGFR2–MYC caveat")
if "two transcript-level patterns replicated across four cohorts" not in t: fails.append("abstract phrase missing")

# ---------- S10 vs joint: single-gene sensitivity shifts ----------
with open(os.path.join(REPO, "d3_results", "external_cox_9test.tsv"), encoding="utf-8") as f:
    rd = csv.DictReader(f, delimiter="\t"); joint = {}
    for r in rd:
        if r.get("cohort") in ("GSE84437", "GSE62254", "GSE15459"):
            joint[(r["cohort"], r["gene"])] = float(r.get("HR_per_SD") or r.get("HR") or 0)
with open(os.path.join(REPO, "d3_results", "external_single_gene_sensitivity.tsv"), encoding="utf-8") as f:
    rd = csv.DictReader(f, delimiter="\t"); single = {}
    for r in rd:
        if r.get("cohort") in ("GSE84437", "GSE62254", "GSE15459"):
            single[(r["cohort"], r["gene"])] = float(r.get("HR_per_SD") or r.get("HR") or 0)
shifts = {k: (single[k] / joint[k] - 1) * 100 for k in joint if k in single and joint[k] > 0}
mx = max(shifts.items(), key=lambda kv: abs(kv[1]))
print("[S10] max single-gene shift:", mx[0], f"{mx[1]:+.1f}%")
if not (mx[0] == ("GSE62254", "IGF2BP1") and abs(mx[1] - 23.1) < 0.6):
    fails.append(f"max shift {mx}")
for k, lim in [(("GSE62254", "IGF2BP2"), 2.0), (("GSE62254", "IGF2BP3"), 2.0)]:
    if abs(shifts.get(k, 99)) > lim: fails.append(f"{k} shift {shifts.get(k):.2f}% > 2%")
if "within 2% (1.32 and 1.26)" not in t: fails.append("text 1.32/1.26 claim missing")
if "model-form dependence, not robustness" not in t: fails.append("text model-form phrase missing")

# ---------- S11 zero-OS ----------
with open(os.path.join(REPO, "d3_results", "external_zero_os_sensitivity.tsv"), encoding="utf-8") as f:
    rd = csv.DictReader(f, delimiter="\t"); z0 = {}
    for r in rd:
        if r.get("cohort") in ("GSE84437", "GSE62254", "GSE15459"):
            z0[(r["cohort"], r["gene"])] = float(r.get("HR_per_SD") or r.get("HR") or 0)
zshifts = {k: (z0[k] / joint[k] - 1) * 100 for k in joint if k in z0 and joint[k] > 0}
zmx = max(zshifts.items(), key=lambda kv: abs(kv[1]))
print("[S11] max zero-OS shift:", zmx[0], f"{zmx[1]:+.2f}%")
if abs(zmx[1]) > 1.0: fails.append(f"zero-OS max shift {zmx[1]:.2f}% > 1%")
if "changed no hazard ratio by more than 1% (Supplementary Table S11)" not in t: fails.append("text zero-OS claim missing")

# ---------- ledger counts & Table 1 row sums ----------
led = open(os.path.join(REPO, "manuscript", "S1_claims_ledger.md"), encoding="utf-8").read()
cnt = Counter()
for ln in led.split("\n"):
    if re.match(r"^\| \d+ \|", ln):
        c = [x.strip() for x in ln.strip("|").split("|")]
        cnt[(c[3], c[4])] += 1
bp1p, bp1a = cnt[("IGF2BP1", "pro-oncogenic (mechanism)")], cnt[("IGF2BP1", "anti-oncogenic (mechanism)")]
bp2, bp3 = cnt[("IGF2BP2", "pro-oncogenic (mechanism)")], cnt[("IGF2BP3 (IMP3)", "pro-oncogenic (mechanism)")]
total_rows = sum(cnt.values())
print(f"[ledger] BP1 {bp1p}+{bp1a}, BP2 {bp2}, BP3 {bp3} => {bp1p+bp1a+bp2+bp3} directional; rows {total_rows}")
if (bp1p, bp1a, bp2, bp3, total_rows) != (7, 1, 6, 9, 59):
    fails.append(f"ledger counts differ: {bp1p},{bp1a},{bp2},{bp3},{total_rows}")
if "**23 directional mechanism claims: IGF2BP1 7 pro/1 anti, IGF2BP2 6 pro, IGF2BP3 9 pro**" not in t:
    fails.append("table1 total row count mismatch")
if "**59**" not in t: fails.append("table1 total 59 missing")
# Table 1 n-column sum must equal 59
i1 = t.find("## Table 1."); i1e = t.find("## Table 2.", i1)
t1 = [ln for ln in t[i1:i1e].split("\n") if ln.startswith("| IGF2BP") or ln.startswith("| m6A")]
ns = []
for ln in t1:
    c = [x.strip().replace("*", "") for x in ln.strip().strip("|").split("|")]
    ns.append((c[0][:45], int(c[1])))
print("[Table1] rows:", ns)
s = sum(n for _, n in ns)
if s != 59: fails.append(f"Table 1 n-column sum {s} != 59")

print(f"[claims] fails: {len(fails)}")
for x in fails: print("  -", x)
print("CLAIMS GATE:", "PASS" if not fails else "FAIL")
sys.exit(1 if fails else 0)
