# Robustness Audit of IGF2BP1/2/3–Overall Survival Associations in Gastric Adenocarcinoma: A Preregistered Reanalysis Across Representation Forms and Three Non-Overlapping Cohorts

**Working draft v0.3 — 2026-12-07**（v0.2→v0.3：成稿 v0.2 审查 P1×3 + P2×7；含扩展模型归因修正与 S21 分解；修订台账 = fix_plan_v0.2.md + 00_修订对照）
Target journal: Genes (MDPI), Bioinformatics section. Template skeleton: Genes 2026;17:1540.
Preregistration: OSF https://osf.io/x8rn3 (created 2026-12-06, embargoed to 2029-12-06, to be released publicly at submission); public repository: https://github.com/Qiyu-Jiang/stad-igf2bp-audit (commit chain f5d1256 → e5b48d6 → a7a426f → 6337793 → 77cc87d → cdbb0be → dc62774 → 7318edc → bc187dc).

**[Author/affiliation placeholders — to be filled]**

---

## Abstract

The insulin-like growth factor 2 mRNA-binding proteins (IGF2BP1/2/3) are oncofetal m6A-reader proteins with repeatedly reported oncogenic roles in gastric cancer; their prognostic implications have not been tested under a single prespecified model. We conducted a preregistered robustness audit of the IGF2BP1/2/3 tumor-mRNA association with overall survival in gastric adenocarcinoma. In TCGA-STAD (369 patients, 146 deaths; Cox models adjusted for age, sex and stage; Benjamini–Hochberg families locked before fitting), no median-split marker passed the primary family (all q ≥ 0.29). The continuous IGF2BP1 score passed the prespecified family at the boundary (HR 1.25 per SD, 95% CI 1.04–1.50, q = 0.049) but was not replicated in three non-overlapping gastric-cancer cohorts (nine gene tests; the only BH-passing external association involved IGF2BP2 in ACRG, HR 1.34, q = 0.040) and was confined to the TCGA patients without Lauren labels. In matched tumor–adjacent pairs all three genes were upregulated, and within-family mRNA correlations were the only transcript-level pattern replicating across four cohorts (ρ 0.21–0.45). In the Human Protein Atlas, IGF2BP2 was the only family member with consistently detectable (high/medium) protein. Prognostic signals in this family are gene-, cohort- and model-form–dependent; what replicates is the tumor–normal expression direction and within-family covariation, not a survival association.

**Keywords:** IGF2BP1; IGF2BP2; IGF2BP3; IMP3; gastric adenocarcinoma; overall survival; preregistration; robustness audit; TCGA; m6A

---

## 1. Introduction

Gastric cancer remains one of the leading causes of cancer death worldwide, and its molecular heterogeneity — chromosomal instability, microsatellite instability, Epstein–Barr virus and genomic-stable subtypes — translates into heterogeneous prognosis even within stage-matched cohorts [1]. The insulin-like growth factor 2 mRNA-binding protein family (IGF2BP1/IMP1, IGF2BP2/IMP2, IGF2BP3/IMP3) are oncofetal m6A-reader proteins implicated in mRNA stability, translation and localization. In gastric cancer, a PubMed search (2015–2026, details in Section 2.1 and Table 1) returned 60 claims papers touching the family. Among the eight IGF2BP1 mechanism studies carrying an explicit directional claim, seven reported pro-oncogenic and one anti-oncogenic effects — a directly contradictory pair of mechanistic expectations — while the IGF2BP2 and IGF2BP3 mechanism claims were uniformly pro-oncogenic (n = 6 and 8; Table 1, Table S1).

These mechanism studies, however, do not test the *prognostic inference* that follows from them: if a family member is oncogenic, its tumor mRNA level should associate with shorter survival; if it is protective, with longer survival. Published prognostic statements for this family in gastric cancer come from heterogeneous cohorts, heterogeneous model forms (single-gene versus multi-gene adjustment), heterogeneous expression representations (median splits versus continuous per-SD scores) and, in most cases, no multiple-testing control across the family.

This study is not a discovery study. Following the design of a recent robustness audit in lung adenocarcinoma [2], we asked a single prespecified question — does the IGF2BP1/2/3 tumor-mRNA level associate with overall survival in gastric adenocarcinoma under one locked model — and then stress-tested any signal for representation dependence (median split versus continuous; unadjusted versus adjusted), cohort dependence (TCGA versus three non-overlapping gastric-cancer cohorts) and analytic-form dependence (joint versus single-gene specification). The analysis plan was frozen in a public repository before model fitting, the plan was registered with a third-party timestamp (OSF), and every amendment is dated and justified by data availability rather than by results (Section 2.11).

---

## 2. Materials and Methods

### 2.1. Data sources, cohort assembly and accounting

The primary expression source was the UCSC Xena cohort `TCGA.STAD.sampleMap/HiSeqV2` [3] (downloaded 2026-12-03; 24,621,812 bytes, MD5 69fc1900e286351bd54e431b556d7bca; 20,530 gene rows; 415 primary-tumor (`-01`) and 35 adjacent-normal (`-11`) samples; values are log2(normalized count + 1) and were used as stored without re-transformation, per the frozen scale clause). A five-point machine check (byte count, gzip integrity, header composition, overlap with the GDC manifest, MD5) was executed before analysis (script `02a` in the repository).

The TCGA clinical cohort was assembled as follows: 450 Xena expression columns → 415 primary-tumor samples → intersection with the GDC manifest of 412 primary tumors = 411 patients → complete clinical covariates (age, sex, stage, OS time and event) = **369 patients (146 OS events; 124 PFI events)**. Every filtering step is recorded in the cohort accounting file (Supplementary Table S2). Lauren classification was taken from cBioPortal `stad_tcga_pub` [4] (Nature 2014 release): 284 of 412 patients labeled (Intestinal 196, Diffuse 69, Mixed 19); coverage in the analysis cohort was 234/369 = 63.4%, below the prespecified 80% threshold, so the plan's Branch B was locked automatically: Lauren enters only as an interaction-test family, not as a stratifying primary model.

The ever-smoking covariate specified in analysis plan v1.2 was removed in the dated amendment v1.2.1 (2026-12-05, public repository commit e5b48d6, message marked "BEFORE any model fitting"): the smoking-history field is empty for all STAD patients in all three canonical sources (PanCanAtlas follow-up 0/369, GDC demographic 0/412, no column in the CDR). No other covariate changed.

### 2.2. Outcomes, covariates and expression representation

Overall survival (OS) time (days) and vital status were taken from the TCGA clinical data resource; progression-free interval (PFI) was analyzed by Kaplan–Meier/log-rank only (descriptive, no adjusted PFI model, per plan). Covariates for all TCGA models: age > 65 years, sex, stage III–IV. Expression representation followed the frozen plan: median-split (dichotomized at the cohort median, primary model M2), continuous per-SD z-score (M3) and three-knot restricted-cubic-spline shape checks (RCS; Harrell basis [5]; knots at the 10th/50th/90th percentiles; non-linearity tested against the linear model at 1 df and overall association tested against the no-gene model at 2 df).

### 2.3. Primary model ladder and multiple-testing families

All Cox models used Efron handling of ties (lifelines 0.30.3) [6]. The prespecified families were: (i) M2 primary — the three IGF2BP median-split indicators entered simultaneously with the covariates (3 tests, Benjamini–Hochberg (BH) within family [7]); (ii) M1 — each gene alone with covariates (3 tests, BH); (iii) M3 — each gene as a continuous per-SD score with the other two genes held linear in the model (3 tests, BH); (iv) KM/log-rank for OS (3) and for PFI (3); (v) RCS non-linearity (3) and RCS overall association (3); (vi) Lauren interaction (3 single-interaction tests plus one joint 3-df test); (vii) external re-estimation family (9 tests; Section 2.4); (viii) expanded model — M2e (3) and M3e (3) with Lauren and four-level ICD-O-3 site added to the covariates, Lauren-labeled subset (Section 3.5); (ix) co-expression, one BH family per dataset; (x) GSEA, FDR within comparison. The non-estimability rule (a model that fails to converge contributes p = 1 to its family denominator) was locked before fitting; it was never triggered.

### 2.4. External cohorts and the nine-test family

Three non-overlapping gastric-cancer cohorts with OS were obtained before any external model was fitted (independence is defined as non-overlapping patients; Section 2.5) (rule: a cohort enters the family if and only if its OS table is actually retrieved and field-verified first). GSE84437 [8] (Illumina HumanHT-12 v3; 433 unique tumor patients after removing 50 samples of the `[III]` sub-series that carry no survival fields; OS in months in the series-matrix characteristics; covariates age, sex, pT (T3/T4 vs other) and pN (N-positive vs N0)). GSE62254/ACRG [9] (Affymetrix U133Plus2; 300 patients; OS and censoring from the Cristescu 2015 supplementary tables using the authors' censoring definition; covariates age, sex, stage III–IV). GSE15459 [10] (Affymetrix U133Plus2; 200 expression columns of which 8 marked `[EXCLUDED]` by the GEO depositors were removed; 192 patients matched to the outcome spreadsheet; covariates age, sex, stage III–IV). Transformations followed the frozen scale clause: log2(x + 1) for GSE84437 and GSE15459 (linear-range raw values), stored scale unchanged for GSE62254 (the IGF2BP genes span 0.99–2.69 in the committed analysis matrix; the depositor statement "RMA with Affymetrix Power Tools" implies a log2-scale range of ~0–16, inconsistent with these values — verbatim statement and discrepancy flagged in Supplementary Note S9). Gene-level matrices were built by probe-to-gene remapping from the platform annotation files (median collapse; multi-mapping probes discarded). Because the scale of GSE62254 could not be resolved, all cross-cohort expression analyses were performed rank-invariantly (Spearman) or on per-cohort standardized values, and the nine-test family used per-cohort z-standardization.

The nine-test family re-estimated each IGF2BP gene's continuous per-SD effect in each cohort under the prespecified M3 specification — the three standardized genes entered simultaneously, with cohort-specific covariates (Section 2.3) — matching the template's external model. A single-gene sensitivity version was run for the supplementary materials. Cross-cohort patient overlap between GSE84437 and ACRG was audited by expression-profile identity correlation (Section 2.5) because both cohorts originate from the same institution.

### 2.5. Cross-cohort patient-identity audit

Genes common to two cohorts were z-scored within each cohort (GSE84437 × GSE84433: 19,569 genes; GSE84437 × ACRG: 17,175 genes after removing 9,959 genes with missing values in GSE84437), sample vectors were centered and normalized, and all pairwise Pearson correlations were computed. As a positive control, GSE84433 (the `[II]` sub-series of GSE84437, same platform and same patients) was correlated against GSE84437; a median best-match r ≥ 0.95 was set before the cross-platform comparison as the threshold demonstrating that the method can recognize identical patients.

### 2.6. Co-expression panel

A nine-variable panel — IGF2BP1, IGF2BP2, IGF2BP3, MYC, ERBB2 (HER2), FGFR2, CDKN2A, SOX2, TP53 — plus age was assembled in each of the four datasets (TCGA, GSE84437, GSE62254/ACRG, GSE15459), yielding 45 variable pairs per dataset (the analysis plan's original count of "36 pairs" was a combinatorial miscount of ten variables, corrected with a dated note in plan P5). Pearson correlation was the prespecified primary method; Spearman correlation was reported alongside as a declared sensitivity because the GSE62254 measurement scale is unresolved (rank-invariant argument). The Benjamini–Hochberg correction was applied within each dataset family (45 tests).

### 2.7. Gene set enrichment analysis

GSEA was restricted to TCGA: three comparisons (IGF2BP1/2/3 median-split high versus low; 184/185 samples per split) against the 50 MSigDB Hallmark gene sets (h.all.v2024.1.Hs.symbols.gmt) [12,13], 1000 phenotype permutations, fixed seed (20261206), signal-to-noise ranking metric, FDR computed within each comparison. Because the phenotype label order that gseapy [11] derives from first occurrence put the "low" group first in all three comparisons, the enrichment scores were sign-normalized after fitting (recorded per row in the output, column `nes_sign_normalized`), so that a positive normalized enrichment score (NES) always denotes enrichment in the IGF2BP-high group. The implementation (gseapy 1.3.2) differs from the template in the gseapy version (1.3.2 here versus 1.3.1 in the template), the size filters applied (10–1000 here versus 15–500; all 50 Hallmark sets span 31–200 genes, so no set was affected) and the Hallmark release (2024.1 here versus 2026.1 in the template); all three differences are stated here for transparency. All 150 result rows are reported in Supplementary Table S12.

### 2.8. Human Protein Atlas

Gastric-cancer immunohistochemistry for IGF2BP1/2/3 was recorded per antibody (IGF2BP1: HPA021367, HPA062273; IGF2BP2: HPA035145, CAB017126; IGF2BP3: HPA076951) from the Human Protein Atlas [14] (version 26.0), including staining counts (high/medium/low/not detected per patients). HPA protein evidence is reported descriptively alongside the survival results and is not interpreted as mechanistic corroboration.

### 2.9. Multiple-testing map

The complete family map (Supplementary Table S3) mirrors analysis plan P5; the expanded model (+Lauren +site) was executed after the primary analyses upon confirming site-field availability (Section 2.11). Five analyses were added after peer review of the execution packages as descriptive attachments and do not belong to any prespecified family — the expression-profile identity audit, the 32-pair tumor–adjacent direction test, the single-gene external sensitivity, the zero-OS sensitivity and the Lauren-label/tissue-source-site decomposition of the boundary signal (Supplementary Tables S4, S16, S10, S11 and S21); the template reports analogous descriptive additions.

### 2.10. Software and reproducibility

Python 3.12 (pandas, numpy, scipy, lifelines 0.30.3, gseapy 1.3.2). Every download script performs byte-count and MD5 assertions before analysis; every analysis script is versioned in the public repository; every headline number in this paper has a one-command reproduction entry in the repository VERIFY file.

### 2.11. Preregistration, plan amendments and use of generative AI

The analysis plan (v1.2, 2026-12-03) was frozen in the public repository before any outcome model was fitted; the plan was registered at OSF (https://osf.io/x8rn3) on 2026-12-06, still before any external-cohort model was fitted. Two dated amendments exist, both triggered by data availability and neither by results: v1.2.1 (removal of the ever-smoking covariate, unobtainable for STAD in all three canonical sources) and the P5 combinatorial correction (36 → 45 co-expression pairs; 10 variables, C(10,2) = 45). A third dated entry (2026-12-07) records that the plan's expanded model (+Lauren +site; P3/P5) was executed after the primary analyses, upon confirming that the site field is fully populated in the clinical data resource (ICD-O-3 site, 369/369) — the model specification was not changed relative to the frozen plan, and the results are reported in Section 3.5 and Supplementary Table S20 regardless of outcome. A post-review descriptive decomposition of the boundary signal by Lauren-label status and tissue source site was added as Supplementary Table S21 after the second review round; it belongs to no prespecified family. The repository commit chain preserves the full sequence. **Use of generative AI:** During the preparation of this work, the authors used Hermes Agent (Nous Research; GLM model) for analysis-code generation, independent statistical re-computation and manuscript drafting/editing. All analyses followed the preregistered plan; the authors reviewed and verified all outputs and take full responsibility for the content.

---

## 3. Results

### 3.1. Cohort assembly

The TCGA analysis cohort comprised 369 patients (146 OS deaths, 124 PFI events); median age, sex and stage distribution and the full 450 → 415 → 411 → 369 accounting chain are given in Supplementary Table S2. Lauren coverage was 63.4% (Branch B). The external cohorts comprised 433 (209 deaths), 300 (148 deaths) and 192 (95 deaths) patients for GSE84437, ACRG and GSE15459, respectively; all covariate fields were complete (zero missingness) in all three cohorts.

### 3.2. Primary median-split tests are null

Under the primary M2 model (three median-split indicators entered simultaneously with age, sex and stage), no IGF2BP gene was associated with OS: IGF2BP1 HR 1.26 (95% CI 0.89–1.77, p = 0.198, q = 0.297); IGF2BP2 HR 0.79 (0.56–1.10, p = 0.161, q = 0.297); IGF2BP3 HR 1.15 (0.81–1.64, p = 0.434, q = 0.434) (Table 2). The single-gene (M1) and continuous (M3) representations are shown alongside in Table 2 to expose representation dependence within the same data: the continuous IGF2BP1 score passed the prespecified family at the boundary (HR 1.25 per SD, 95% CI 1.04–1.50, p = 0.016, q = 0.049), the only family member to do so in the TCGA arm. Restricted-cubic-spline models showed no departure from linearity for any gene (non-linearity q ≥ 0.73), and the overall RCS association of IGF2BP1 was nominal only (LR 6.14, 2 df, p = 0.046, q = 0.139).

### 3.3. Progression-free interval

In the descriptive Kaplan–Meier/log-rank family (no adjusted PFI model, per plan), IGF2BP1 median-split PFI reached the family threshold (log-rank p = 0.0060, q = 0.018; 73/184 events in the high group versus 51/185 in the low), while OS did not (p = 0.081, q = 0.244) (Supplementary Table S5).

### 3.4. Lauren interaction tests are null

No gene-by-Lauren interaction was significant (per-gene p = 0.46/0.78/0.50; joint 3-df likelihood ratio 1.39, p = 0.708, n = 215).

### 3.5. Expanded model (+Lauren +site): null; the boundary signal is a sample-composition effect

The plan's expanded specification — the three-gene joint model with Lauren and four-level ICD-O-3 topography added to the covariates, fitted on the Lauren-labeled complete-case subset (n = 234, 83 events; site filled 369/369: cardia 87, fundus/body 136, antrum/distal 135, NOS/other 11) — was executed after the primary analyses (Section 2.11). No gene passed BH in either representation (median-split IGF2BP1 HR 0.84, 95% CI 0.51–1.38, q = 0.72; continuous IGF2BP1 HR 1.09, 95% CI 0.83–1.43, q = 0.73; all six tests null, Supplementary Table S20). On the Lauren-labeled subset, the continuous IGF2BP1 estimate was already null before any Lauren or topography adjustment (HR 1.11, 95% CI 0.85–1.44); adding Lauren gave 1.12 (0.86–1.47) and adding topography 1.09 (0.83–1.43). The boundary signal was instead concentrated in the 135 patients without Lauren labels (HR 1.50, 95% CI 1.14–1.98), 60 of whom came from a single tissue source site (TCGA-VQ); excluding that site (n = 309) gave HR 1.21, 95% CI 0.97–1.50, p = 0.089. The continuous IGF2BP1 estimate is therefore unstable to sample composition rather than attenuated by covariate adjustment (Supplementary Tables S20/S21; the decomposition is a post-review descriptive attachment).

### 3.6. External re-estimation: one of nine tests passes BH, and IGF2BP1 is not replicated

Under the prespecified joint specification (the three standardized genes entered simultaneously with cohort-specific covariates), the nine-test family yielded exactly one BH-passing result: in ACRG, higher IGF2BP2 associated with worse OS (HR 1.34 per SD, 95% CI 1.10–1.65, p = 0.0044, q = 0.040). IGF2BP3 in ACRG was nominal (HR 1.24, p = 0.020, q = 0.088), as was IGF2BP3 in GSE15459 (HR 1.22, p = 0.082, q = 0.246). IGF2BP1 was null in all three external cohorts (HR 0.96, 0.86 and 1.14; all q ≥ 0.38) — the TCGA continuous IGF2BP1 signal (q = 0.049) did not replicate, and in ACRG the IGF2BP1 estimate changed direction upon joint adjustment (single-gene 1.06 versus joint 0.86), a within-paper example of conditional-estimate instability (Figure 3; Table 3). Sensitivity analyses (single-gene specification; exclusion of the three OS = 0 perioperative deaths in GSE84437 and GSE15459) changed no hazard ratio by more than 1% (Supplementary Tables S10/S11), and the ACRG signal was not driven by the three expression-outlier samples identified in the identity audit.

### 3.7. Patient-identity audit and tumor–adjacent direction

The identity audit behaved as designed: every GSE84433 sample matched a GSE84437 sample with r ≥ 0.97 (median 0.99), whereas all 129,900 cross-platform GSE84437 × ACRG pairs ranged from −0.5 to 0.64 (99.9th percentile 0.42), and among the 5,805 sex- and age-consistent pairs the maximum was 0.49 with only three pairs beyond the cross-platform 99.9th percentile (random expectation 5.8). The two Yonsei cohorts are therefore treated as same-institution, non-overlapping-patient, different-platform cohorts, and GSE15459 remains the only institution-independent replication arm (Supplementary Note S4). In the 32 matched TCGA tumor–adjacent-normal pairs, all three genes were upregulated in tumors (IGF2BP1 25 up/7 down, median log2 difference +2.05; IGF2BP2 27/5, +1.86; IGF2BP3 30/2, +3.60; Wilcoxon p = 3.3 × 10⁻⁴, 3.1 × 10⁻⁶ and 4.1 × 10⁻⁸).

### 3.8. Co-expression: only the within-family correlations replicate

Across the four datasets, the three within-family correlations (IGF2BP1–2, 1–3, 2–3) were significant under both the primary Pearson and the sensitivity Spearman analyses (ρ 0.21–0.45; all q ≤ 1.7 × 10⁻⁴), (Figure 4; Supplementary Table S13). No partner-gene correlation replicated across cohorts: IGF2BP1–MYC was significant only in GSE84437 (ρ = 0.28; TCGA ρ = 0.01, ACRG ρ = 0.06, GSE15459 ρ = 0.03), and IGF2BP3–SOX2 only in TCGA and GSE84437 (ρ 0.15–0.18). The count of nominally significant pairs (q < 0.05, Pearson primary) was 18/25/13/12 in TCGA/84437/ACRG/15459; under Spearman, 21/23/15/11. MYC associations are reported strictly as transcript covariation.

### 3.9. GSEA: no gene set passes FDR < 0.05

After sign normalization, proliferation programs were nominally enriched in the IGF2BP2-high group (G2M_CHECKPOINT NES +1.88, FDR 0.092; E2F_TARGETS +1.82, FDR 0.067; MYC_TARGETS_V2 +1.74, FDR 0.082) and, at weaker evidence, in the IGF2BP3-high group, whereas interferon-alpha/gamma response was nominally enriched in the IGF2BP1-low group (NES −1.82/−1.72, FDR 0.17). No set passed FDR < 0.05 in any comparison; all 150 rows are in Supplementary Table S12 (Figure 5).

### 3.10. HPA protein correlates

In the Human Protein Atlas (version 26.0), gastric-cancer IHC showed no high/medium staining for IGF2BP1 with either antibody (0/12 and 0/10 patients; low staining in 2/12 with HPA021367), high/medium staining for IGF2BP2 with both antibodies (8/8 and 10/11 patients) and high/medium staining for IGF2BP3 in 2/12 patients. IGF2BP2 is thus the only family member with consistently detectable (high/medium) protein in gastric cancer; this is reported as a descriptive parallel to the ACRG IGF2BP2 survival signal and not as mechanistic corroboration.

---

## 4. Discussion

The prespecified headline of this audit is negative: in a locked model, no IGF2BP median-split marker associated with overall survival in TCGA-STAD, and across three external cohorts only one of nine re-estimated tests passed multiple-testing control. What did replicate — and what did not — is informative in exactly the way the audit genre is designed to expose.

First, representation dependence. The only TCGA signal (continuous IGF2BP1, q = 0.049) appeared under the continuous per-SD representation while the primary median-split representation was null, mirroring the template's finding that dichotomization and continuous scoring of the same data can disagree. The signal then failed to replicate in all three external cohorts, and in ACRG the IGF2BP1 estimate reversed direction when the three family members were entered jointly (single-gene 1.06 versus joint 0.86) — a concrete demonstration that single-gene estimates in this family are sensitive to whether the correlated family members are included (conditional estimation). The expanded model (+Lauren +site) was null in both representations (q ≥ 0.72), and a post-review decomposition showed why: the boundary estimate was already null on the Lauren-labeled subset before any adjustment (HR 1.11) and was confined to the 135 patients without Lauren labels — a subgroup dominated by one tissue source site — becoming null when that site is excluded (HR 1.21, p = 0.089). The boundary signal is a sample-composition effect within TCGA, not a covariate-adjustment effect.

Second, gene and cohort dependence. The single BH-passing external result involved a different family member (IGF2BP2 in ACRG, HR 1.34) in a same-institution, non-overlapping-patient cohort on a different platform; IGF2BP3 showed nominally consistent directions in ACRG and GSE15459. The protein-level parallel — IGF2BP2 is the only family member with consistently detectable (high/medium) protein in gastric cancer in the Human Protein Atlas — is reported as a coincidence of gene identity across data modalities and explicitly not as corroboration.

Third, what did replicate. Two transcript-level facts were stable across all four datasets and both correlation methods: the within-family covariation of IGF2BP1/2/3 and (in the TCGA matched pairs) the tumor-versus-adjacent up-regulation of all three genes. Both are compatible with shared regulation of the family in gastric cancer and neither constitutes evidence of a prognostic association.

Fourth, the enrichment analyses were null at the prespecified threshold: proliferation programs showed nominal enrichment in IGF2BP2/3-high tumors and interferon programs in IGF2BP1-low tumors, all with FDR > 0.05, and are reported only as hypothesis-generating context.

Limitations. This audit tests mRNA-level associations under one model form per prespecified family; it has no functional experiments, cannot address protein-level mechanisms, could not control for smoking (field absent in all sources), used Lauren only as an interaction test because coverage was 63.4%, and inherited an unresolved measurement-scale question for GSE62254 (handled by rank-invariant methods). The ACRG cohort shares its institution with GSE84437; the expression-profile identity audit found no patient-level overlap, but residual institutional effects cannot be excluded. Finally, the preregistered design deliberately caps the exploratory space: the null primary result and the fragmented secondary signals should be interpreted within the families that were locked before model fitting.

---

## 5. Conclusions

In a preregistered robustness audit of IGF2BP1/2/3 tumor mRNA levels and overall survival in gastric adenocarcinoma: (i) no median-split IGF2BP marker associated with OS in TCGA-STAD under the primary model; (ii) the single continuous signal that passed the prespecified family at the boundary (IGF2BP1, q = 0.049) was not replicated in three non-overlapping cohorts; (iii) the only BH-passing external association involved a different family member (IGF2BP2 in ACRG, q = 0.040) and was not observed in TCGA or GSE15459; (iv) the reproducible findings were the tumor-versus-adjacent up-regulation of all three genes and the within-family covariation, not a survival association. Mechanism-derived prognostic claims for this family in gastric cancer should therefore be re-examined under prespecified, single-model designs before being used clinically.

---

## Table 1. Ledger of IGF2BP-family claims in gastric cancer (PubMed 2015–2026).

| Category | n | Direction-bearing studies | Representative claims (ref. no.) |
|---|---|---|---|
| IGF2BP1 mechanism studies with directional claim | **8** | **7 pro-oncogenic / 1 anti-oncogenic** (contradictory pair) | anti-oncogenic: Cancer Sci 2024 [15]; pro-oncogenic: [16–22] |
| IGF2BP2 mechanism studies with directional claim | **6** | pro-oncogenic (uniform) | [23–28] |
| IGF2BP3 mechanism studies with directional claim | **8** | pro-oncogenic (uniform) | e.g., "H19-PEG10/IGF2BP3 axis promotes gastric cancer progression" (PMID 29088808) [29]; "IGF2BP3 … potential oncogene … target of miR-34a" (PMID 28399871) [30]; all rows [29–36] |
| IGF2BP3 IHC/clinicopathological | see S1 | expression-outcome descriptive | [38] |
| IGF2BP3 meta-analysis | 1 | prognostic meta | [37] |
| m6A/other-context papers mentioning the family | see S1 | — | [40–42] (full ledger in Table S1) |
| **Total ledger** | **60** | **22 directional mechanism claims: IGF2BP1 7 pro/1 anti, IGF2BP2 6 pro, IGF2BP3 8 pro** | full per-study ledger in Table S1 |

*Source: PubMed search and classification (2026-12-03; search strings and raw API returns in the public repository). Counting rule: mechanism studies (cell/animal/molecular-axis) that experimentally implicate the family member in a directional role, including upstream-axis studies — applied consistently across family members. Among the eight IGF2BP1 mechanism studies carrying an explicit directional claim, 7 are pro-oncogenic and 1 anti-oncogenic; the IGF2BP2 (n = 6) and IGF2BP3 (n = 8) mechanism claims are uniformly pro-oncogenic. Not counted: one IGF2BP2 polymorphism–outcome study (PMID 26115082 [43], not a mechanism experiment) and one direction-ambiguous paper (PMID 38448411 [39], NFAT1/IRF1 anti-tumor context, annotated context). The full 60-row ledger with per-study direction is Table S1.*

## Table 2. TCGA main arm (n = 369, 146 OS deaths; Cox, Efron; BH within prespecified family).

| Family | Gene | Representation | HR | 95% CI | p | q (family) |
|---|---|---|---|---|---|---|
| M2 primary (joint) | IGF2BP1 | median split | 1.26 | 0.89–1.77 | 0.198 | 0.297 |
| M2 primary (joint) | IGF2BP2 | median split | 0.79 | 0.56–1.10 | 0.161 | 0.297 |
| M2 primary (joint) | IGF2BP3 | median split | 1.15 | 0.81–1.64 | 0.434 | 0.434 |
| M1 single-gene | IGF2BP1 | median split | 1.29 | 0.93–1.79 | 0.128 | 0.312 |
| M1 single-gene | IGF2BP2 | median split | 0.83 | 0.60–1.14 | 0.248 | 0.312 |
| M1 single-gene | IGF2BP3 | median split | 1.18 | 0.85–1.64 | 0.312 | 0.312 |
| M3 continuous | IGF2BP1 | per SD | 1.25 | 1.04–1.50 | 0.016 | **0.049** |
| M3 continuous | IGF2BP2 | per SD | 0.91 | 0.75–1.09 | 0.287 | 0.431 |
| M3 continuous | IGF2BP3 | per SD | 1.01 | 0.82–1.24 | 0.928 | 0.928 |

All models adjusted for age > 65, sex and stage III–IV. KM/log-rank (descriptive): OS — IGF2BP1 p = 0.081 (q = 0.244), IGF2BP2 p = 0.247, IGF2BP3 p = 0.428; PFI — IGF2BP1 p = 0.0060 (**q = 0.018**), IGF2BP2 p = 0.887, IGF2BP3 p = 0.996. RCS: non-linearity q ≥ 0.73 for all genes; overall association — IGF2BP1 LR 6.14 (2 df) p = 0.046 (q = 0.139), IGF2BP2 p = 0.541, IGF2BP3 p = 0.914. Lauren interaction: per-gene p = 0.46/0.78/0.50; joint 3-df p = 0.708.

## Table 3. External nine-test family (M3 joint three-gene model, per-cohort covariates; BH 9 tests).

| Cohort | Gene | n | Events | HR per SD | 95% CI | p | q (BH) |
|---|---|---|---|---|---|---|---|
| GSE84437 | IGF2BP1 | 433 | 209 | 0.96 | 0.83–1.12 | 0.598 | 0.598 |
| GSE84437 | IGF2BP2 | 433 | 209 | 0.95 | 0.81–1.10 | 0.474 | 0.533 |
| GSE84437 | IGF2BP3 | 433 | 209 | 1.08 | 0.93–1.26 | 0.299 | 0.385 |
| GSE62254/ACRG | IGF2BP1 | 300 | 148 | 0.86 | 0.69–1.07 | 0.175 | 0.385 |
| GSE62254/ACRG | IGF2BP2 | 300 | 148 | 1.34 | 1.10–1.65 | 0.0044 | **0.040** |
| GSE62254/ACRG | IGF2BP3 | 300 | 148 | 1.24 | 1.04–1.49 | 0.020 | 0.088 |
| GSE15459 | IGF2BP1 | 192 | 95 | 1.14 | 0.90–1.45 | 0.273 | 0.385 |
| GSE15459 | IGF2BP2 | 192 | 95 | 0.88 | 0.70–1.10 | 0.265 | 0.385 |
| GSE15459 | IGF2BP3 | 192 | 95 | 1.22 | 0.98–1.52 | 0.082 | 0.246 |

Covariates: GSE84437 — age > 65, sex, pT (T3/T4), pN-positive; ACRG and GSE15459 — age > 65, sex, stage III–IV. Sensitivities (Supplementary Tables S10/S11): single-gene specification (ACRG IGF2BP2 HR 1.32, p = 0.0025; IGF2BP3 HR 1.26, p = 0.0082 — reported as model-form dependence, not as primary) and exclusion of OS = 0 perioperative deaths (GSE84437 n = 431, GSE15459 n = 191; all HRs changed by < 1%).

## Table 4. Within-family co-expression correlations (Pearson primary / Spearman sensitivity; BH per dataset, 45 tests).

| Dataset | IGF2BP1–2 ρ (q_P / q_S) | IGF2BP1–3 ρ (q_P / q_S) | IGF2BP2–3 ρ (q_P / q_S) |
|---|---|---|---|
| TCGA 369 | 0.27 (<0.001 / 2.8e-4) | 0.45 (<0.001 / 7.1e-17) | 0.34 (<0.001 / 1.5e-12) |
| GSE84437 433 | 0.35 (<0.001 / 1.8e-13) | 0.26 (<0.001 / 6.6e-9) | 0.40 (<0.001 / 3.7e-17) |
| ACRG 300 | 0.31 (<0.001 / 1.9e-6) | 0.44 (<0.001 / 1.4e-8) | 0.32 (<0.001 / 2.3e-8) |
| GSE15459 192 | 0.35 (<0.001 / 1.2e-5) | 0.33 (<0.001 / 1.8e-4) | 0.39 (<0.001 / 1.7e-6) |

All 45-pair × 4-dataset values (both methods) in Supplementary Table S13.

## Figure legends

- **Figure 1.** Cohort assembly and audit flow (TCGA 450 → 415 → 411 → 369; external cohorts; expanded model; family map).
- **Figure 2.** Kaplan–Meier curves, TCGA median splits, unadjusted: (a) OS IGF2BP1/2/3 (prespecified family), (b) PFI IGF2BP1 (descriptive, not model-adjusted).
- **Figure 3.** External nine-test forest plot: HR per SD with 95% CI per cohort/gene (joint M3 specification); single-gene sensitivity overlay.
- **Figure 4.** Co-expression heatmap: 10-variable panel, four datasets, Pearson primary (Spearman in Table S13); within-family correlations highlighted.
- **Figure 5.** GSEA NES heatmap: 50 Hallmark sets × three comparisons (sign-normalized; FDR annotated for FDR < 0.25; no set passes FDR < 0.05 in any comparison; full numeric results in Table S12).

## Supplementary materials (S1–S14 + audit-specific attachments)

S1 full 60-paper claims ledger; S2 cohort accounting; S3 multiple-testing family map; S4 patient-identity audit (full distributions); S5 KM/log-rank (OS + PFI); S6 M1/M2/M3 full coefficient tables; S7 RCS curves and statistics; S8 Lauren interaction; S9 GSE62254 scale note (verbatim depositor statement + discrepancy); S10 single-gene external sensitivity; S11 zero-OS sensitivity; S12 GSEA 150 rows; S13 co-expression 45 pairs × 4 datasets (Pearson + Spearman); S14 HPA per antibody; plus S15 patient-identity audit detail, S16 32-pair direction, S17 external KM descriptive curves, S18 IGF2BP distribution sanity checks, S19 software/version manifest, S20 expanded model (+Lauren +site), S21 Lauren-label/tissue-source-site decomposition of the boundary signal (post-review descriptive).

---

## [To be completed before submission]

- References (claims ledger PMIDs from `02_证据_raw/API返回/claim_papers_STAD_分类表.csv`; template and method citations)
- Table S1 per-study direction annotations (from the reviewed classification)
- Author list, contributions, funding, data availability (repository + OSF), AI-assistance statement per MDPI policy
- Cover letter: preregistration (OSF x8rn3), negative-result framing, journal-fit paragraph
