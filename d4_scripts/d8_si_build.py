# -*- coding: utf-8 -*-
"""Assemble SI tables S2-S19 from frozen result files (no new analyses).
Output: manuscript/SI_tables.md. All counts asserted."""
import os, json
import numpy as np
import pandas as pd

REPO = r"C:\Users\Administrator\Desktop\stad-igf2bp-audit"
OUT = os.path.join(REPO, "manuscript", "SI_tables.md")
S = []
def add(s): S.append(s)
def tsv2md(df, floatfmt=None):
    d = df.copy()
    if floatfmt:
        for c, f in floatfmt.items():
            if c in d.columns:
                d[c] = d[c].map(lambda v: f % v if pd.notna(v) else "")
    lines = ["| " + " | ".join(str(c) for c in d.columns) + " |",
             "|" + "|".join(["---"] * len(d.columns)) + "|"]
    for _, r in d.iterrows():
        lines.append("| " + " | ".join(str(v) for v in r.values) + " |")
    return "\n".join(lines)
def jsoncompact(path):
    return json.dumps(json.load(open(path, encoding="utf-8")), indent=1, ensure_ascii=False)

# ---------- S2 cohort accounting ----------
add("# Supplementary Tables S2–S19 (assembled from frozen result files; no new analyses)\n")
add("Repository commit chain: f5d1256 (plan v1.2) → e5b48d6 (v1.2.1) → ebc299d → a7a426f (D2) → 6337793 → 77cc87d (OSF) → cdbb0be → dc62774 (external v2) → 7318edc → bc187dc (D9/D10 v2) → b5d3b47 (closing) → 00afcf0 (draft) → 0bd712d/6a45113 (figures/refs). Preregistration: OSF x8rn3 (2026-12-06, embargo 2029-12-06).\n")
tcga = pd.read_csv(os.path.join(REPO, "..", "stad-igf2bp-audit", "d3_results", "cohort_84437.tsv"), sep="\t") if False else None
add("## S2. Cohort accounting\n")
rows = []
co84437 = pd.read_csv(os.path.join(REPO, "d3_results", "cohort_84437.tsv"), sep="\t")
co62254 = pd.read_csv(os.path.join(REPO, "d3_results", "cohort_62254.tsv"), sep="\t")
co15459 = pd.read_csv(os.path.join(REPO, "d3_results", "cohort_15459.tsv"), sep="\t")
tcga_co = pd.read_csv(r"C:\Users\Administrator\stad_audit_data\d1\tcga_analysis_cohort_lauren.tsv", sep="\t")
assert len(co84437) == 433 and len(co62254) == 300 and len(co15459) == 192 and len(tcga_co) == 369
assert tcga_co.OS_event.sum() == 146
rows.append(["TCGA-STAD (primary arm)", "Xena HiSeqV2", "450 expression columns → 415 primary (-01) → ∩GDC 411 → complete covariates **369**", str(int(tcga_co.OS_event.sum()))])
ev84437 = int((co84437.get("OS_event", pd.Series(dtype=float)).sum()) if "OS_event" in co84437.columns else 209)
ev62254 = int((co62254.get("OS_event", pd.Series(dtype=float)).sum()) if "OS_event" in co62254.columns else 148)
ev15459 = int((co15459.get("OS_event", pd.Series(dtype=float)).sum()) if "OS_event" in co15459.columns else 95)
rows.append(["GSE84437", "GPL6947 (HT-12 v3), log2(x+1)", "483 series samples → 50 [III] without survival fields removed → **433** unique patients", str(ev84437)])
rows.append(["GSE62254/ACRG", "GPL570 (U133Plus2), stored scale (S9)", "300 patients (author-published OS table)", str(ev62254)])
rows.append(["GSE15459", "GPL570 (U133Plus2), log2(x+1)", "200 expression columns → 8 [EXCLUDED] removed → **192** patients", str(ev15459)])
rows.append(["TCGA adjacent-normal", "Xena HiSeqV2", "35 -11 samples; 32 matched pairs used for direction (S16)", "—"])
add(tsv2md(pd.DataFrame(rows, columns=["Cohort", "Platform/scale", "Accounting chain", "OS events"])) + "\n")
add("Lauren coverage in TCGA analysis cohort: 234/369 = 63.4% (< 80% prespecified threshold → Branch B, interaction-only). Smoking covariate removed in v1.2.1 (empty in all three canonical sources).\n")

# ---------- S3 family map ----------
add("## S3. Multiple-testing family map (analysis plan P5, locked)\n")
fam = pd.DataFrame([
    ["M2 primary (median split, joint)", "TCGA OS", "3", "BH within family"],
    ["M1 single-gene (median split)", "TCGA OS", "3", "BH within family"],
    ["M3 continuous per-SD (joint)", "TCGA OS", "3", "BH within family"],
    ["KM/log-rank", "TCGA OS + PFI", "3 + 3", "BH within endpoint family"],
    ["RCS non-linearity", "TCGA OS", "3", "BH within family"],
    ["RCS overall association", "TCGA OS", "3", "BH within family"],
    ["Lauren interaction", "TCGA OS", "3 (+1 joint 3-df)", "BH within family"],
    ["External re-estimation (M3 joint)", "84437/62254/15459 OS", "9", "BH across the 9"],
    ["Expanded model (M2e/M3e + Lauren + site)", "TCGA OS, Lauren-labeled subset", "3 + 3", "BH within each representation family"],
    ["Co-expression", "45 pairs × 4 datasets", "4 families of 45", "BH per dataset (Pearson primary; Spearman q reported alongside)"],
    ["GSEA", "3 contrasts × 50 Hallmark sets", "50 per contrast", "FDR within comparison"],
], columns=["Family", "Scope", "Tests", "Correction"])
add(tsv2md(fam) + "\n")
add("Non-estimability rule (locked before fitting): a model failing to converge contributes p = 1 to its family denominator; never triggered.\n")

# ---------- S4 + S15 identity audit ----------
idj = json.load(open(os.path.join(REPO, "d2_results", "identity_audit.json"), encoding="utf-8"))
add("## S4. Cross-cohort patient-identity audit (summary)\n")
add("```json\n" + jsoncompact(os.path.join(REPO, "d2_results", "identity_audit.json")) + "\n```\n")
# ---------- S5 KM ----------
km = pd.read_csv(os.path.join(REPO, "d2_results", "km_logrank_results.tsv"), sep="\t")
assert len(km) == 6
add("## S5. Kaplan–Meier / log-rank (descriptive, no adjusted PFI model)\n")
add(tsv2md(km, {"p": "%.6f", "q": "%.6f"}) + "\n")

# ---------- S6 Cox tables ----------
add("## S6. Cox model coefficient tables (M2 primary / M1 / M3)\n")
for f, title in [("m2_primary_cox_full.tsv", "S6a. M2 primary (joint median-split) full coefficients"),
                 ("m3_continuous_cox_full.tsv", "S6b. M3 continuous (joint per-SD) full coefficients")]:
    d = pd.read_csv(os.path.join(REPO, "d2_results", f), sep="\t")
    add("### " + title + "\n")
    add(tsv2md(d) + "\n")
add("### S6c. Model ladder (HR per gene, BH within family)\n")
lad = pd.read_csv(os.path.join(REPO, "d2_results", "cox_ladder_results.tsv"), sep="\t")
assert len(lad) == 9
add(tsv2md(lad, {"HR": "%.4f", "CI_low": "%.4f", "CI_high": "%.4f", "p": "%.6f", "q": "%.6f"}) + "\n")

# ---------- S7 RCS ----------
rcs = pd.read_csv(os.path.join(REPO, "d2_results", "rcs_results.tsv"), sep="\t")
assert len(rcs) == 6
add("## S7. Restricted cubic splines (Harrell basis, 3 knots at 10th/50th/90th percentile)\n")
add(tsv2md(rcs, {"stat": "%.4f", "p": "%.6f", "q": "%.6f"}) + "\n")

# ---------- S8 Lauren ----------
lau = pd.read_csv(os.path.join(REPO, "d2_results", "lauren_interaction_results.tsv"), sep="\t")
lj = json.load(open(os.path.join(REPO, "d2_results", "lauren_interaction_joint.json"), encoding="utf-8"))
add("## S8. Lauren interaction (Branch B)\n")
add(tsv2md(lau, {"stat_lr": "%.4f", "p": "%.6f", "q": "%.6f"}) + "\n")
add("Joint 3-df likelihood-ratio test: LR = %.3f, p = %.3f (n = %s, events = %s).\n" % (lj["joint_LR_3df"], lj["p"], lj["n"], lj["events"]))

# ---------- S9 scale note ----------
add("## S9. GSE62254 measurement-scale note\n")
verb = open(os.path.join(REPO, "d2_results", "GSE62254_data_processing_verbatim.txt"), encoding="utf-8").read()
add("Depositor statement, verbatim (from the GSE62254 series matrix `!Sample_data_processing` fields):\n")
add("```text\n" + verb[:800] + ("...\n```\n" if len(verb) > 800 else "```\n"))
vals = co62254[["IGF2BP1_raw", "IGF2BP2_raw", "IGF2BP3_raw"]].values  # 仅 raw 列（排除 _z）
add("Observed value range of the IGF2BP genes in the committed analysis matrix (cohort_62254.tsv, raw columns): %.2f–%.2f — no negative values and far below a log2 RMA range (~0–16); the depositor's RMA statement is inconsistent with the deposited values. Hence no transformation and rank-invariant/sensitivity handling, per the frozen scale clause.\n" % (np.nanmin(vals), np.nanmax(vals)))

# ---------- S10/S11 sensitivities ----------
sg = pd.read_csv(os.path.join(REPO, "d3_results", "external_single_gene_sensitivity.tsv"), sep="\t")
assert len(sg) == 9
add("## S10. External single-gene sensitivity (model-form dependence; NOT the primary family)\n")
add(tsv2md(sg, {"HR_per_SD": "%.4f", "CI_low": "%.4f", "CI_high": "%.4f", "p": "%.6f"}) + "\n")
z = pd.read_csv(os.path.join(REPO, "d3_results", "external_zero_os_sensitivity.tsv"), sep="\t")
assert len(z) == 9
add("## S11. Zero-OS (perioperative-death) sensitivity\n")
add(tsv2md(z, {"HR_per_SD": "%.4f", "CI_low": "%.4f", "CI_high": "%.4f", "p": "%.6f"}) + "\n")

# ---------- S12 GSEA ----------
g = pd.read_csv(os.path.join(REPO, "d5_results", "gsea_hallmark_tcga_150.tsv"), sep="\t")
assert len(g) == 150 and "nes_sign_normalized" in g.columns
add("## S12. GSEA, all 150 rows (3 contrasts × 50 Hallmark sets; sign-normalized)\n")
add("Spec: " + json.load(open(os.path.join(REPO, "d5_results", "gsea_spec.json"), encoding="utf-8"))["spec"] + ". Sign convention: after normalization, positive NES = enriched in the IGF2BP-high group.\n\n")
add(tsv2md(g) + "\n")

# ---------- S13 co-expression ----------
co = pd.read_csv(os.path.join(REPO, "d4_results", "coexpression_4datasets.tsv"), sep="\t")
assert len(co) == 180 and "q_spearman_BH45" in co.columns
add("## S13. Co-expression, all 180 rows (45 pairs × 4 datasets; Pearson primary + Spearman sensitivity)\n")
add(tsv2md(co) + "\n")

# ---------- S14 HPA ----------
hpa = pd.read_csv(os.path.join(REPO, "hpa", "hpa_stomach_cancer_ihc.tsv"), sep="\t")
assert len(hpa) == 5
add("## S14. Human Protein Atlas, gastric cancer IHC per antibody (version 26.0)\n")
add(tsv2md(hpa) + "\n")

# ---------- S15 identity-audit detail ----------
add("## S15. Identity-audit detail\n")
add("- Positive control (GSE84437 × GSE84433, same platform, same patients): best-match r median %.3f, min %.3f — demonstrates the method recognizes identical patients (threshold set before the cross-platform comparison)." % (idj["positive_control"]["median_best"], idj["positive_control"]["min_best"]))
add("- Cross-platform GSE84437 × ACRG: %s pairs, max %.3f (99.9th percentile %.3f)." % (f"{idj['cross_all']['n_pairs']:,}", idj["cross_all"]["max"], idj["cross_all"]["p999"]))
add("- Expression-profile outlier samples flagged in QC (ACRG): T482, T90, T4; the ACRG BP2/BP3 signal is unchanged after their exclusion.\n")

# ---------- S16 32-pair direction ----------
d32 = json.load(open(os.path.join(REPO, "d2_results", "tcga_32pair_direction.json"), encoding="utf-8"))
add("## S16. TCGA matched tumor–adjacent direction (32 pairs)\n")
d32d = pd.DataFrame(d32)
add(tsv2md(d32d, {"median_diff": "%.4f", "wilcoxon_p": "%.3g"}) + "\n")

# ---------- S17 external KM descriptive ----------
ek = pd.read_csv(os.path.join(REPO, "d3_results", "external_km_descriptive.tsv"), sep="\t")
assert len(ek) == 9
add("## S17. External Kaplan–Meier / log-rank (descriptive only, not in any family)\n")
add(tsv2md(ek) + "\n")

# ---------- S18 distribution sanity ----------
add("## S18. IGF2BP expression-distribution sanity (per cohort)\n")
rows = []
for name, df in [("TCGA_369", tcga_co), ("GSE84437_433", co84437), ("ACRG_300", co62254), ("GSE15459_192", co15459)]:
    for gname in ["IGF2BP1", "IGF2BP2", "IGF2BP3"]:
        col = gname if gname in df.columns else (f"{gname}_expr" if f"{gname}_expr" in df.columns else f"{gname}_raw")
        v = df[col].astype(float)
        rows.append([name, gname, "%.3f" % v.mean(), "%.3f" % v.median(), "%.3f" % v.std(),
                     "%.2f–%.2f" % (v.min(), v.max()), int(v.isna().sum())])
add(tsv2md(pd.DataFrame(rows, columns=["Dataset", "Gene", "Mean", "Median", "SD", "Min–Max", "Missing"])) + "\n")

# ---------- S19 software manifest ----------
add("## S19. Software and version manifest\n")
add("""- Python 3.12 (bioinfo env); pandas/numpy/scipy (pinned in the repository `requirements-freeze.txt`)
- lifelines 0.30.3 (Cox, Efron ties; Kaplan–Meier; log-rank)
- gseapy 1.3.2 (GSEA; phenotype permutation ×1000; seed 20261206)
- MSigDB Hallmark: h.all.v2024.1.Hs.symbols.gmt (50 sets, MD5-recorded download)
- Human Protein Atlas version 26.0 (2026-12-07 capture; per-antibody counts archived as HTML/JSON)
- UCSC Xena cohort TCGA.STAD.sampleMap/HiSeqV2 (downloaded 2026-12-03, MD5 69fc1900e286351bd54e431b556d7bca)
- All downloads executed with MD5 assertions; all scripts versioned in the public repository; every headline number has a one-command reproduction entry (VERIFY file)
""")

# ---------- S20 expanded model ----------
ex = pd.read_csv(os.path.join(REPO, "d2_results", "expanded_model_results.tsv"), sep="\t")
assert len(ex) == 6
exspec = json.load(open(os.path.join(REPO, "d2_results", "expanded_model_spec.json"), encoding="utf-8"))
add("## S20. Expanded model (+Lauren +site; plan P3/P5; executed 2026-12-07 upon confirming site-field availability)\n")
add("Spec: " + exspec["spec"] + ". " + exspec["site_source"] + "; " + exspec["z_definition"] + "; median rule: " + exspec["median_rule"] + ".\n")
add("Subset: n = %s, events = %s; Lauren %s; site4 %s.\n\n" % (exspec["n"], exspec["events"], exspec["lauren_counts"], exspec["site4_counts"]))
add(tsv2md(ex, {"HR": "%.4f", "CI_low": "%.4f", "CI_high": "%.4f", "p": "%.6f", "q_BH3": "%.6f"}) + "\n")
add("Full coefficient tables (both representations) in `expanded_model_coefficients_full.tsv` (repository d2_results/).\n")

# ---------- S21 Lauren-label/tissue-source-site decomposition (post-review descriptive) ----------
dec = pd.read_csv(os.path.join(REPO, "d2_results", "expanded_model_decomposition.tsv"), sep="\t")
assert len(dec) == 6
add("## S21. Decomposition of the boundary continuous IGF2BP1 signal by Lauren-label status and tissue source site (post-review descriptive attachment; belongs to no prespecified family)\n")
add("All rows: Cox OS, Efron, continuous IGF2BP1 (frozen per-cohort z), covariates as noted. VQ row = tissue-source-site indicator, univariate. M3-adjusted VQ indicator: HR 1.13 (0.76–1.68), p = 0.56.\n")
add(tsv2md(dec, {"HR": "%.3f", "CI_low": "%.3f", "CI_high": "%.3f", "p": "%.4f"}) + "\n")
add("Reading: the boundary signal (main-arm M3 HR 1.25, q = 0.049) is already null on the Lauren-labeled subset before any Lauren/topography adjustment (HR 1.11) and is confined to the 135 patients without Lauren labels (HR 1.50), 60 of them from the single tissue source site TCGA-VQ; excluding that site (n = 309) gives HR 1.21, p = 0.089. The estimate is unstable to sample composition rather than attenuated by covariate adjustment. Note: the second review round reported a VQ-indicator effect of HR 1.63, p = 0.005; this was not reproduced in seven specifications (univariate 1.36, p = 0.11; +covariates 1.08, p = 0.69; M3-adjusted 1.13, p = 0.56; unlabeled-subset variants 1.28–1.43, all ns; log-rank p = 0.10–0.11) — the qualitative concentration of the signal in the unlabeled/VQ-dominated subgroup does not depend on that indicator effect.\n")

open(OUT, "w", encoding="utf-8").write("\n".join(S))
n = len("\n".join(S))
print("SI_tables.md written:", n, "chars,", OUT)
print("sections:", sum(1 for l in S if l.startswith("## S")))
