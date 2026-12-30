# GATES v0.6 — 2026-12-30 (post AutoClaw 2026-12-30 复审修订)

All four gates are committed under `verify/` and run from the repository root with the
deposition environment (Python 3.12, pandas/numpy/scipy/lifelines/gseapy/matplotlib/python-docx).

## 1. verify_numbers.py — numeric traceability
```
[index] result files: 43 | sourced values: 7969 | ledger rows: 59
[index] dirs: d1_results, d2_results, d3_results, d4_results, d5_results, hpa
[prose] traced numeric tokens: 271
[word-form] mapped: [('one', 1), ('two', 2), ('three', 3), ('four', 4), ('five', 5), ('six', 6), ('seven', 7), ('eight', 8), ('nine', 9)]
[VIOLATIONS] none — all numeric tokens traced
NUMBERS GATE: PASS (exit 0)
```
(Repo-only index; 43 committed result files. d1_results/ was added in v0.6 so the gate no
longer depends on the archived raw-data directory.)

## 2. verify_citation_semantics.py — citation-number semantics
```
[semantic] 20/20 citation-semantics assertions passed
SEMANTIC GATE: PASS (exit 0)
```
(v0.5 had 19 assertions; +1 for the new Table 1 pharmacogenomic row; the IHC row assertion
now expects n = 2.)

## 3. verify_summary_claims.py — quantitative summary sentences
```
[S13] IGF2BP3-CDKN2A: Pearson r 0.26-0.49, max q 5.05e-05; Spearman 0.19-0.50, max q 0.00538
[S10] max single-gene shift: ('GSE62254', 'IGF2BP1') +23.1%
[S11] max zero-OS shift: ('GSE84437', 'IGF2BP2') -0.82%
[ledger] BP1 7+1, BP2 6, BP3 9 => 23 directional; rows 59
[Table1] rows: 8, 6, 9, 2, 1, 1, 1, 2, 29  (sum 59)
[claims] fails: 0
CLAIMS GATE: PASS (exit 0)
```

## 4. fig1_qc.py — Figure 1 geometry + connection semantics
```
QC summary: boxes=24 arrows=25 texts=24 | ERRORS=0
FIG1 STRICT QC: PASS (exit 0)
```
Checks: C1 box overlap, C2 text margin ≥ 0.9 mm inside its box (labels must not cover boxes),
C3 minimum segment length, C4 arrow segments must not cross any box or text, C5 text–text overlap,
L1 allowed link types (start = source/cohort box, end = analysis box; the only analysis→analysis
link is Lauren interaction → expanded model), L2 the required connection list of the review
§2.4 (25 links, no duplicates), L3 every arrow endpoint lies on its box boundary.

## 5. Document checks (v0.6 build)
| Item | Result |
|---|---|
| Submission .docx | 156 paragraphs, 4 tables, 5 embedded figures, 50 references 1..50, 0 duplicated passages (>40 chars) |
| Supplementary .docx | 83 paragraphs, 19 tables, `STAD_IGF2BP_Genes_Supplementary_S1-S22_v1.0.docx` |
| Abstract | 199 words (limit 200) |
| Discussion | 980 words, 5 paragraphs (≥ 900) |
| Main text (body, excl. references) | 6,267 words |
| Table 1 n-column sum | 59 (8+6+9+2+1+1+1+2+29) |
| Backticks / asterisk runs in SI docx | 0 / 0 |
| Figure 1 | 2920 px wide = 434 dpi at 17.1 cm (≥ 300 dpi), PNG + TIFF; 24 boxes / 25 arrows, all box text 6.1 pt |
| docx core properties | author "STAD audit authors", revision 1 (reset by python-docx at build end) |
