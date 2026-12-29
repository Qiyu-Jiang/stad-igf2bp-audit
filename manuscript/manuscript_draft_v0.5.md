# Robustness Audit of IGF2BP1/2/3–Overall Survival Associations in Gastric Adenocarcinoma: A Preregistered Reanalysis Across Representation Forms and Three Non-Overlapping Cohorts

**Working draft v0.5 — 2026-12-30**（v0.3→v0.4：文体改写 = 成稿 v0.3 审查「叙事结构与论证方式」诊断的最小路径；数字零改动；键引用制）

**[Author/affiliation placeholders — to be filled]**

---

## Abstract

IGF2BP1/2/3 are oncofetal m6A readers with repeatedly reported oncogenic roles in gastric cancer, but their prognostic implications lack a prespecified test. We preregistered a robustness audit of their association with overall survival in gastric adenocarcinoma. In TCGA-STAD (369 patients, 146 deaths; age-, sex-, stage-adjusted Cox; Benjamini–Hochberg families locked), no median-split marker passed the primary family (all q ≥ 0.29); a median-split IGF2BP1 progression-free-interval signal (log-rank q = 0.018) was unadjusted. The continuous IGF2BP1 score passed the prespecified family at the boundary (HR 1.25 per SD, q = 0.049) but did not replicate in three non-overlapping cohorts. The only BH-passing external association involved IGF2BP2 in ACRG (HR 1.34, q = 0.040). In a post hoc decomposition it was attenuated on the Lauren-labeled subset (HR 1.11) and nominal in the 135 patients without labels (HR 1.50; interaction P = 0.11). In matched tumor–adjacent pairs all three genes were upregulated, and two transcript-level patterns replicated across four cohorts: the within-family correlations (q < 3 × 10⁻⁴) and an IGF2BP3–CDKN2A correlation (r 0.26–0.49). Only IGF2BP2 showed consistently detectable (high/medium) protein in the Human Protein Atlas. Prognostic signals are gene-, cohort- and model-form–dependent; what replicates is tumor–normal direction and transcript-level covariation, not a survival association.

**Keywords:** IGF2BP1; IGF2BP2; IGF2BP3; IMP3; gastric adenocarcinoma; overall survival; preregistration; robustness audit; TCGA; m6A

---

## 1. Introduction

Gastric cancer remains one of the leading causes of cancer death worldwide. Its molecular heterogeneity — chromosomal instability, microsatellite instability, Epstein–Barr virus and genomic-stable subtypes — translates into heterogeneous prognosis even within stage-matched cohorts [1]. Much of this heterogeneity is organized at the post-transcriptional level. RNA-binding proteins and N6-methyladenosine (m6A) readers determine which transcripts are stabilized, translated and exported, and several of these regulators act as epithelial transcriptome orchestrators in gastric cancer, coupling immune-metabolic states to therapeutic vulnerability [2]. The insulin-like growth factor 2 mRNA-binding protein family (IGF2BP1/IMP1, IGF2BP2/IMP2, IGF2BP3/IMP3) sits at the center of this layer. The three proteins are oncofetal m6A readers: they recognize distinct target transcripts through their RNA-recognition domains and determine transcript stability, translation and localization [3]. They are barely detectable in most adult tissues, re-expressed at high levels in embryogenesis and in cancer, and in gastric cancer the epitranscriptomic landscape is increasingly described in their terms [3]. Which of their target programs matter clinically remains contested.

What the mechanism literature says about this family in gastric cancer is not one story but two. A PubMed search (2015–2026, Table 1) returned 59 claims papers touching the family. Among the mechanism studies that carry an explicit directional claim, the IGF2BP2 and IGF2BP3 literature is uniformly pro-oncogenic [4–5]: each gene is reported to promote progression, immune escape or metabolic rewiring. IGF2BP1 is the exception: its mechanism literature points both ways — seven studies report pro-oncogenic effects [6–12], and one reports tumor suppression through MYC degradation [13]. If any of these reports were read as a prognostic prediction, the two camps predict opposite survival gradients for the same gene. These predictions have not been tested under a single prespecified model. Published prognostic statements for the family come from heterogeneous cohorts, heterogeneous model forms and heterogeneous expression representations, usually without multiple-testing control, so the field cannot currently tell whether the directional claims survive translation to the population level.

We therefore conducted a preregistered robustness audit. Following the design of a recent robustness audit in lung adenocarcinoma [14], we asked a single prespecified question: does the IGF2BP1/2/3 tumor-mRNA level associate with overall survival in gastric adenocarcinoma under one locked model? We then stress-tested whatever signal emerged for representation dependence, cohort dependence and analytic-form dependence. We froze the analysis plan in a public repository and registered it before model fitting, and every amendment is dated and justified by data availability rather than by results (Section 2.11). The audit returned one boundary-level signal whose post hoc decomposition was compatible with a sample-composition effect rather than a biological one — the most instructive result of the exercise.

---

## 2. Materials and Methods

### 2.1. Data sources, cohort assembly and accounting

We obtained the primary expression data from the UCSC Xena cohort TCGA.STAD.sampleMap/HiSeqV2 [15] (downloaded 2026-12-03; 20,530 gene rows; 415 primary-tumor (−01) and 35 adjacent-normal (−11) samples; values are log2(normalized count + 1) and were used as stored without re-transformation, per the frozen scale clause; file byte count and MD5 in Supplementary Table S19). We executed a five-point machine check (byte count, gzip integrity, header composition, overlap with the GDC manifest, MD5) before any analysis. We assembled the TCGA clinical cohort as follows: 450 Xena expression columns → 415 primary-tumor samples → intersection with the GDC manifest of 412 primary tumors = 411 patients → complete clinical covariates (age, sex, stage, OS time and event) = 369 patients (146 OS events; 124 PFI events). Every filtering step is recorded in the cohort accounting file (Supplementary Table S2). We took Lauren classification from cBioPortal stad_tcga_pub [16] (Nature 2014 release): 284 of 412 patients labeled (Intestinal 196, Diffuse 69, Mixed 19); coverage in the analysis cohort was 234/369 = 63.4%, below the prespecified 80% threshold, so the plan's interaction-only branch was locked automatically: Lauren enters only as an interaction-test family, not as a stratifying primary model.

The ever-smoking covariate specified in the frozen plan was removed in the first dated amendment (2026-12-05, dated and applied before any model fitting; public repository): we found the smoking-history field empty for all STAD patients in all three canonical sources (PanCanAtlas follow-up 0/369, GDC demographic 0/412, no column in the CDR). No other covariate changed.

### 2.2. Outcomes, covariates and expression representation

We took overall survival (OS) time (days) and vital status from the TCGA clinical data resource; progression-free interval (PFI) was analyzed by Kaplan–Meier/log-rank only (descriptive, no adjusted PFI model, per plan). Covariates for all TCGA models: age > 65 years, sex, stage III–IV. We represented expression in three prespecified forms: median-split (dichotomized at the cohort median, primary model), continuous per-SD z-score, and three-knot restricted-cubic-spline shape checks (RCS; Harrell basis [17]; knots at the 10th/50th/90th percentiles; non-linearity tested against the linear model at 1 df and overall association tested against the no-gene model at 2 df).

### 2.3. Model ladder and multiple-testing families

We fitted all Cox models with Efron handling of ties (lifelines 0.30.3) [18]. The prespecified families were: (i) the primary family — the three IGF2BP median-split indicators entered simultaneously with the covariates (3 tests, Benjamini–Hochberg (BH) within family [19]); (ii) single-gene median-split models, each gene alone with covariates (3 tests, BH); (iii) continuous per-SD models, each gene as a continuous score with the other two genes held linear in the model (3 tests, BH); (iv) KM/log-rank for OS (3) and for PFI (3); (v) RCS non-linearity (3) and RCS overall association (3); (vi) Lauren interaction (3 single-interaction tests plus one joint 3-df test); (vii) external re-estimation family (9 tests; Section 2.4); (viii) the plan's expanded model — median-split (3) and continuous (3) versions with Lauren and four-level ICD-O-3 site added to the covariates, Lauren-labeled subset (Section 3.5); (ix) co-expression, one BH family per dataset; (x) GSEA, FDR within comparison. We locked the non-estimability rule (a model that fails to converge contributes p = 1 to its family denominator) before fitting; it was never triggered.

### 2.4. External cohorts and the nine-test family

We obtained three non-overlapping gastric-cancer cohorts with OS before any external model was fitted (independence is defined as non-overlapping patients; Section 2.5; rule: a cohort enters the family if and only if its OS table is actually retrieved and field-verified first). GSE84437 [20–21] (Illumina HumanHT-12 v3; 433 unique tumor patients after removing 50 samples of the [III] sub-series that carry no survival fields; OS in months in the series-matrix characteristics; covariates age, sex, pT (T3/T4 vs other) and pN (N-positive vs N0)). GSE62254/ACRG [22–23] (Affymetrix U133Plus2; 300 patients; OS and censoring from the Cristescu 2015 supplementary tables using the authors' censoring definition; covariates age, sex, stage III–IV). GSE15459 [24–25] (Affymetrix U133Plus2; 200 expression columns of which 8 marked [EXCLUDED] by the GEO depositors were removed; 192 patients matched to the outcome spreadsheet; covariates age, sex, stage III–IV). Transformations followed the frozen scale clause: log2(x + 1) for GSE84437 and GSE15459 (linear-range raw values), stored scale unchanged for GSE62254 (the IGF2BP genes span 0.99–2.69 in the committed analysis matrix; the depositor statement "RMA with Affymetrix Power Tools" implies a log2-scale range of ~0–16, inconsistent with these values — verbatim statement and discrepancy flagged in Supplementary Note S9). We built gene-level matrices by probe-to-gene remapping from the platform annotation files (median collapse; multi-mapping probes discarded). Because the scale of GSE62254 could not be resolved, we performed all cross-cohort expression analyses rank-invariantly (Spearman) or on per-cohort standardized values, and the nine-test family used per-cohort z-standardization.

We re-estimated each IGF2BP gene's continuous per-SD effect in each cohort under the prespecified joint specification — the three standardized genes entered simultaneously, with cohort-specific covariates (Section 2.3) — matching the external model of Kim et al. [14]. We also ran a single-gene sensitivity version for the supplementary materials. Because both Yonsei cohorts originate from the same institution, we audited cross-cohort patient overlap between GSE84437 and ACRG by expression-profile identity correlation (Section 2.5).

### 2.5. Cross-cohort patient-identity audit

We z-scored the genes common to two cohorts within each cohort (GSE84437 × GSE84433: 19,569 genes; GSE84437 × ACRG: 17,175 genes after dropping, on the GSE84437 side, 9,959 gene rows containing missing values), centered and normalized the sample vectors, and computed all pairwise Pearson correlations. As a positive control, GSE84433 (the [II] sub-series of GSE84437, same platform and same patients) was correlated against GSE84437; we set a median best-match r ≥ 0.95 before the cross-platform comparison as the threshold demonstrating that the method can recognize identical patients.

### 2.6. Co-expression panel

We assembled a nine-variable panel — IGF2BP1, IGF2BP2, IGF2BP3, MYC, ERBB2 (HER2), FGFR2, CDKN2A, SOX2, TP53 — plus age in each of the four datasets (TCGA, GSE84437, GSE62254/ACRG, GSE15459), yielding 45 variable pairs per dataset (the plan's original "36 pairs" was a combinatorial miscount, corrected with a dated note; Section 2.11). We prespecified Pearson correlation as the primary method and reported Spearman correlation alongside as a declared sensitivity because the GSE62254 measurement scale is unresolved (rank-invariant argument). The Benjamini–Hochberg correction was applied within each dataset family (45 tests).

### 2.7. Gene set enrichment analysis

We restricted GSEA to TCGA: three comparisons (IGF2BP1/2/3 median-split high versus low; 184/185 samples per split) against the 50 MSigDB Hallmark gene sets (h.all.v2024.1.Hs.symbols.gmt) [26–27], 1000 phenotype permutations, fixed seed (20261206), signal-to-noise ranking metric, FDR computed within each comparison. Because the phenotype label order that gseapy [28] derives from first occurrence put the "low" group first in all three comparisons, we sign-normalized the enrichment scores after fitting (recorded per row in the output, column nes_sign_normalized), so that a positive normalized enrichment score (NES) always denotes enrichment in the IGF2BP-high group. Our implementation (gseapy 1.3.2) differs from the design of Kim et al. [14] in gseapy version, gene-set size filters and Hallmark release; none of these differences affected the analysis (details in Supplementary Table S19).

### 2.8. Human Protein Atlas

We recorded gastric-cancer immunohistochemistry for IGF2BP1/2/3 per antibody (IGF2BP1: HPA021367, HPA062273; IGF2BP2: HPA035145, CAB017126; IGF2BP3: HPA076951) from the Human Protein Atlas [29] (version 26.0) [30], including staining counts (high/medium/low/not detected per patient). We report HPA protein evidence descriptively alongside the survival results and do not interpret it as mechanistic corroboration.

### 2.9. Multiple-testing map

The complete family map (Supplementary Table S3) mirrors the frozen analysis plan; the expanded model's post-primary execution is documented as the third dated entry in Section 2.11. Five analyses were added after internal review of the execution packages as descriptive attachments and do not belong to any prespecified family — the expression-profile identity audit, the 32-pair tumor–adjacent direction test, the single-gene external sensitivity, the zero-OS sensitivity and the Lauren-label/tissue-source-site decomposition of the boundary signal (Supplementary Tables S4, S16, S10, S11 and S21); the design of Kim et al. [14] reports analogous descriptive additions.

### 2.10. Software and reproducibility

We worked in Python 3.12 (pandas, numpy, scipy, lifelines 0.30.3, gseapy 1.3.2). Every download script performs byte-count and MD5 assertions before analysis; every analysis script is versioned in the public repository; every headline number in this paper has a one-command reproduction entry in the repository VERIFY file (software and version manifest in Supplementary Table S19).

### 2.11. Preregistration, plan amendments and use of generative AI

We froze the analysis plan (v1.2, 2026-12-03) in the public repository before any outcome model was fitted, and registered it at OSF (https://osf.io/x8rn3) on 2026-12-06, still before any external-cohort model was fitted. Two dated amendments exist, both triggered by data availability and neither by results: the first (removal of the ever-smoking covariate, unobtainable for STAD in all three canonical sources) and the second (the plan's combinatorial correction, 36 → 45 co-expression pairs; 10 variables, C(10,2) = 45). A third dated entry (2026-12-07) records that the plan's expanded model (+Lauren +site) was executed after the primary analyses, upon confirming that the site field is fully populated in the clinical data resource (ICD-O-3 site, 369/369) — the model specification was not changed relative to the frozen plan, and we report the results in Section 3.5 and Supplementary Table S20 regardless of outcome. A post-review descriptive decomposition of the boundary signal by Lauren-label status and tissue source site was added as Supplementary Table S21 after the second internal review round; it belongs to no prespecified family. The repository commit chain preserves the full sequence. **Use of generative AI:** During the preparation of this work, the authors used Hermes Agent (Nous Research; [model name and version to be completed by the authors]) for analysis-code generation, statistical re-computation and manuscript drafting/editing, and a separate automated review agent for an independent audit of the package; all analyses followed the preregistered plan; the authors reviewed and verified all outputs and take full responsibility for the content.

---

## 3. Results

### 3.1. Cohort assembly and accounting

We assembled a TCGA analysis cohort of 369 patients (146 OS deaths, 124 PFI events); the median age, sex and stage distributions and the full 450 → 415 → 411 → 369 accounting chain are given in Supplementary Table S2. Lauren labels covered 63.4% of the cohort (156 intestinal, 59 diffuse, 19 mixed), and tumor site was recorded for all 369 patients (cardia 87, fundus/body 136, antrum/distal 135, NOS/other 11). The external cohorts comprised 433 (209 deaths), 300 (148 deaths) and 192 (95 deaths) patients for GSE84437, ACRG and GSE15459, respectively; all covariate fields were complete in all three cohorts (Figure 1).

### 3.2. Association of IGF2BP1/2/3 with overall survival in TCGA-STAD

In unadjusted Kaplan–Meier analysis, the IGF2BP1 median-split OS curves separated early during follow-up and converged thereafter; the IGF2BP2 and IGF2BP3 splits separated only late in follow-up (Figure 2a), and all three log-rank tests were null (IGF2BP1 p = 0.081, q = 0.244; IGF2BP2 p = 0.247; IGF2BP3 p = 0.428). The late separation for IGF2BP2 ran opposite to its uniformly pro-oncogenic mechanism literature, but at p = 0.247 it carries no evidential weight. We then fitted the primary family — the three median-split indicators entered simultaneously with age, sex and stage — and no IGF2BP gene was associated with OS: IGF2BP1 HR 1.26 (95% CI 0.89–1.77, p = 0.198, q = 0.297); IGF2BP2 HR 0.79 (0.56–1.10, p = 0.161, q = 0.297); IGF2BP3 HR 1.15 (0.81–1.64, p = 0.434, q = 0.434) (Table 2; Supplementary Table S6). We show the single-gene and continuous representations alongside in Table 2 to expose representation dependence within the same data: the continuous IGF2BP1 score passed the prespecified family at the boundary (HR 1.25 per SD, 95% CI 1.04–1.50, p = 0.016, q = 0.049), the only family member to do so in the TCGA arm. Restricted-cubic-spline models showed no departure from linearity for any gene (non-linearity q ≥ 0.73), and the overall RCS association of IGF2BP1 was nominal only (LR 6.14, 2 df, p = 0.046, q = 0.139; Supplementary Table S7).

### 3.3. Progression-free interval

In unadjusted Kaplan–Meier analysis of progression-free interval, the IGF2BP1 median-split curves separated early and remained separated through the end of follow-up (Figure 2b): 73 of 184 high-expression patients progressed or died versus 51 of 185 low-expression patients. The log-rank test reached the prespecified family threshold (p = 0.0060, q = 0.018), while the corresponding OS split was null (Section 3.2); the IGF2BP2 and IGF2BP3 splits were null for both endpoints (Supplementary Table S5).

### 3.4. Interaction with Lauren classification

In the 215 patients classified as intestinal or diffuse (the 19 mixed tumors were excluded from the interaction analysis by plan; 71 events), we tested whether the IGF2BP–OS association differs between the histological subtypes. No gene-by-Lauren interaction was significant (per-gene p = 0.46/0.78/0.50; joint 3-df likelihood ratio 1.39, p = 0.708; Supplementary Table S8), so Lauren moved forward only as a covariate in the expanded model (Section 3.5).

### 3.5. Expanded model (+Lauren +site) and decomposition of the boundary signal

We fitted the plan's expanded specification — the three-gene joint model with Lauren and four-level ICD-O-3 topography added to the covariates — on the Lauren-labeled complete-case subset (n = 234, 83 events; site field complete, strata as in Section 3.1) after the primary analyses (Section 2.11). No gene passed BH in either representation (median-split IGF2BP1 HR 0.84, 95% CI 0.51–1.37, q = 0.72; continuous IGF2BP1 HR 1.09, 95% CI 0.83–1.43, q = 0.73; all six tests null, Supplementary Table S20). On the Lauren-labeled subset, the continuous IGF2BP1 estimate was already null before any Lauren or topography adjustment (HR 1.11, 95% CI 0.85–1.44); adding Lauren gave 1.12 (0.86–1.47) and adding topography 1.09 (0.83–1.43). The boundary signal was instead concentrated in the 135 patients without Lauren labels (HR 1.50, 95% CI 1.14–1.98), 60 of whom came from a single tissue source site (TCGA-VQ); excluding that site (n = 309) gave HR 1.21, 95% CI 0.97–1.50, p = 0.089. The continuous IGF2BP1 estimate therefore tracked sample composition rather than covariate adjustment (Supplementary Tables S20/S21; post hoc exploratory tests on the unlabeled versus labeled subsets and on the full cohort versus the VQ-excluded subset gave Wald P = 0.11 and P = 0.80).

### 3.6. External re-estimation in three non-overlapping cohorts

We re-estimated all nine gene effects under the joint specification of Section 2.4. In the Yonsei cohort every estimate stayed near unity (HR 0.96–1.08 per SD, all p ≥ 0.30): despite a uniformly pro-oncogenic mechanism literature, nothing moved (Supplementary Table S17). Exactly one test passed BH: in ACRG, higher IGF2BP2 associated with worse OS (HR 1.34 per SD, 95% CI 1.10–1.65, p = 0.0044, q = 0.040). IGF2BP3 in ACRG was nominal (HR 1.24, p = 0.020, q = 0.088), as was IGF2BP3 in GSE15459 (HR 1.22, p = 0.082, q = 0.246). IGF2BP1 was null in all three external cohorts (HR 0.96, 0.86 and 1.14; all q ≥ 0.38) — the TCGA continuous IGF2BP1 signal (q = 0.049) did not replicate, and in ACRG the IGF2BP1 estimate changed direction upon joint adjustment (single-gene 1.06 versus joint 0.86), a within-paper example of conditional-estimate instability (Figure 3; Table 3). Excluding the three OS = 0 perioperative deaths in GSE84437 and GSE15459 changed no hazard ratio by more than 1% (Supplementary Table S11). The single-gene specification left the ACRG IGF2BP2 and IGF2BP3 estimates within 2% (1.32 and 1.26) but moved IGF2BP1 (1.06 versus 0.86) and GSE15459 IGF2BP2 (0.98 versus 0.88) (Supplementary Table S10) — model-form dependence, not robustness. The ACRG signal was not driven by the three expression-outlier samples identified in the identity audit.

### 3.7. Patient-identity audit and tumor–adjacent direction

We audited patient overlap by expression-profile correlation. The audit behaved as designed: every GSE84433 sample matched a GSE84437 sample with r ≥ 0.97 (median 0.99), whereas all 129,900 cross-platform GSE84437 × ACRG pairs ranged from −0.5 to 0.64 (99.9th percentile 0.42), and among the 5,805 sex- and age-consistent pairs the maximum was 0.49 with only three pairs beyond the cross-platform 99.9th percentile (random expectation 5.8) (Supplementary Table S15). The two Yonsei cohorts are therefore treated as same-institution, non-overlapping-patient, different-platform cohorts, and GSE15459 remains the only institution-independent replication arm (Supplementary Table S4). In the 32 matched TCGA tumor–adjacent-normal pairs, all three genes were upregulated in tumors (IGF2BP1 25 up/7 down, median log2 difference +2.05; IGF2BP2 27/5, +1.86; IGF2BP3 30/2, +3.60; Wilcoxon p = 3.3 × 10⁻⁴, 3.1 × 10⁻⁶ and 4.1 × 10⁻⁸).

### 3.8. Co-expression across four datasets

We assembled the co-expression panel to ask whether the family behaves as a coordinated module and whether any partner gene tracks a family member across cohorts. Two transcript-level patterns replicated in all four datasets under both methods: the three within-family correlations (Pearson r 0.26–0.45; Spearman ρ 0.21–0.44; all q < 3 × 10⁻⁴) and the correlation of IGF2BP3 with CDKN2A (Pearson r 0.26–0.49; all q ≤ 5 × 10⁻⁵), which was also positive for IGF2BP1 in three cohorts (r 0.27–0.31) (Table 4; Figure 4; Supplementary Table S13). Apart from FGFR2–MYC, which was BH-significant in all four datasets but with opposite sign in GSE84437 (+0.22 versus −0.16 to −0.20 elsewhere), the remaining partner-gene correlations were cohort-restricted: IGF2BP1–MYC was significant only in GSE84437 (r 0.28; TCGA 0.01, ACRG 0.06, GSE15459 0.03), IGF2BP2–ERBB2 (r 0.27–0.28), IGF2BP3–SOX2 (r 0.15–0.18) and IGF2BP1–SOX2 (r 0.12–0.18) only in TCGA and GSE84437, and IGF2BP1–FGFR2 was positive in GSE84437 (0.22) but negative in ACRG (−0.18). The count of BH-significant pairs (q < 0.05, Pearson primary) was 18/25/13/12 in TCGA/84437/ACRG/15459; under Spearman, 21/23/15/11. These are transcript covariations, not protein-mechanism claims.

### 3.9. Gene set enrichment analysis

We asked whether the median splits leave a pathway-level footprint. In the IGF2BP2 comparison, proliferation sets carried the strongest enrichment — G2M_CHECKPOINT (NES +1.88, FDR 0.092), E2F_TARGETS (+1.82, FDR 0.067), MYC_TARGETS_V2 (+1.74, FDR 0.082) — while interferon-α/γ response sat at the negative end of the IGF2BP1 comparison (NES −1.82/−1.72, FDR 0.17), and the IGF2BP3 comparison showed the same proliferation tendency at weaker evidence (Figure 5). No set passed FDR < 0.05 in any comparison; we report all 150 rows in Supplementary Table S12.

### 3.10. HPA protein correlates

In the Human Protein Atlas (version 26.0; Supplementary Table S14), gastric-cancer IHC showed no high/medium staining for IGF2BP1 with either antibody (0/12 and 0/10 patients; low staining in 2/12 with HPA021367), high/medium staining for IGF2BP2 with both antibodies (8/8 and 10/11 patients) and high/medium staining for IGF2BP3 in 2/12 patients. IGF2BP2 is thus the only family member with consistently detectable (high/medium) protein in gastric cancer — a descriptive parallel to the ACRG IGF2BP2 survival signal, reported under the descriptive-use rule of Section 2.8.

---

## 4. Discussion

The principal finding of this audit is that none of the IGF2BP family's prognostic expectations survived as a replicated association: the primary median-split family was null, the single continuous signal that passed its family at the boundary dissolved on transfer to three non-overlapping cohorts, and the one external association that did pass BH belonged to a different family member in a same-institution cohort. What the audit exposed instead is more instructive than any of the individual tests: a post hoc decomposition of the boundary signal was compatible with a sample-composition explanation (Section 3.5) — an apparent prognostic signal that tracked which patients happened to carry a covariate label. We consider this the most transferable result of the audit: it shows what a locked-model design can offer a negative field — not a rescue of a weak signal, but a testable, non-biological account of why it may have appeared.

This result speaks directly to the mechanism literature summarized in Table 1. Seven of the eight IGF2BP1 mechanism studies report pro-oncogenic effects — aerobic-glycolysis and immune-escape programs, PD-L1 stabilization, ferroptosis resistance [6–12] — and one reports tumor suppression through MYC degradation [13]. At the mRNA level, this audit offers no prognostic support for either reading. The only TCGA signal compatible with the pro-oncogenic prediction did not survive transfer to any external cohort, and its concentration in the unlabeled subgroup offers no biological reading. We therefore see no mRNA-level evidence for the pro-oncogenic prediction, and none for the anti-oncogenic reading either. Whether IGF2BP1 protein, which showed no high or medium IHC staining in gastric cancer [29], behaves differently cannot be addressed here.

IGF2BP2 presents the opposite configuration, and it deserves separate treatment. Its six mechanism studies are uniformly pro-oncogenic [4,31–35], and the only BH-passing external association in this audit involved exactly that gene (ACRG, HR 1.34 per SD) — partial, direction-consistent support for the pro-oncogenic prediction. That support is, however, bounded. It is cross-cohort-unstable (TCGA HR 0.91, GSE15459 HR 0.88), absent from the primary median-split family, and anchored in a same-institution cohort, so it cannot ground a clinical claim. IGF2BP3 completes the gradient: nine uniformly pro-oncogenic mechanism studies [5,36–43] meet only nominal signals (ACRG q = 0.088; GSE15459 q = 0.246; TCGA q = 0.928). A meta-analysis of 53 studies (8,937 patients) pooled high IMP3 expression to worse overall survival across solid tumors, with gastric cancer among the positive subgroups (HR 2.08) [44], and an IHC series in gastric cancer associated IGF2BP3 with aggressive clinicopathological features [45]; under the prespecified models here the IGF2BP3 associations were nominal at most — the clearest example in this family of mechanism consistency without survival evidence. The enrichment analyses add a transcript-level echo of the same asymmetry: proliferation sets line up behind the IGF2BP2 signal (G2M, E2F and MYC targets, all FDR > 0.05) and interferon programs sit at the IGF2BP1-low end, but no set passes FDR < 0.05 in any comparison. Taken together, the direction of the strongest survival signal in this audit agrees with the dominant direction of the mechanism literature, but its fragility across cohorts is exactly what the mechanism studies cannot see.

A methodological lesson runs alongside, and it generalizes beyond this family. Median dichotomization replaces a measured distribution with a two-group contrast, discards information and can create residual confounding [46]; continuous modeling retains the distribution but is sensitive to which covariates share the model. In this family the two representations disagreed openly — the median-split arm was null while the continuous arm produced the boundary signal — and the disagreement was resolved not by choosing a winner but by the decomposition of Section 3.5: the estimate tracked sample composition more than covariate adjustment. We would encourage audits of comparable claims to build this decomposition step into their design rather than to discover it after the fact. The within-family correlations add a caution of their own: because IGF2BP1/2/3 covary moderately (Pearson r 0.26–0.45; Spearman ρ 0.21–0.44 in every dataset), single-gene estimates are sensitive to whether the correlated family members are included, as the ACRG IGF2BP1 reversal (1.06 single-gene versus 0.86 joint) illustrates. The transcript-level facts that did replicate — tumor-versus-adjacent up-regulation of all three genes, the within-family covariation and the IGF2BP3–CDKN2A correlation — are compatible with shared regulation of the family in gastric cancer [2] or with shared cellular states and sample composition, which these data cannot distinguish, and constitute neither support nor refutation of a prognostic role. This parallels the lung-cancer audit, where IGF2BP2/3–SOX2 covariation was likewise the replicable transcript-level fact [14]; in gastric cancer the SOX2 correlations appear in only two of the four datasets, whereas the CDKN2A correlation with IGF2BP3 survived all four. The m6A-reader biology of the family — transcript stabilization and translational control [2] — makes these correlations mechanistically plausible, but plausibility is exactly what correlation cannot supply. Where a prognostic role, if any, will be established is at the protein level: the appropriate next step is RIP/CLIP-style target validation and quantitative IHC scored in the same patients whose survival is being modeled. These are proposed experiments, not completed results.

This audit remains limited by what mRNA-level associations under one model form per prespecified family can say: there are no functional experiments, protein-level mechanisms are out of reach, smoking could not be controlled (field absent in all sources), Lauren entered as an interaction test and, in the expanded model, as a covariate, because coverage was 63.4%, and the GSE62254 measurement scale is unresolved (handled by rank-invariant methods). The decomposition of Section 3.5 is a post hoc descriptive analysis and its tests are exploratory. Progression-free interval could not be examined in the external cohorts, which lack PFI. The HPA data are descriptive parallels drawn from different antibodies and patients and are not matched to the survival cohorts. The ACRG cohort shares its institution with GSE84437; the identity audit found no patient-level overlap, but residual institutional effects cannot be excluded.

---

## 5. Conclusions

In this preregistered audit, no IGF2BP median-split marker associated with overall survival in TCGA-STAD under the primary model. The single continuous signal that passed its family at the boundary (IGF2BP1, q = 0.049) was not replicated in three non-overlapping cohorts, and a post hoc decomposition was compatible with a sample-composition effect within TCGA. The only BH-passing external association involved a different family member (IGF2BP2 in ACRG, q = 0.040) and was not observed in TCGA or GSE15459. Across four cohorts, the reproducible transcript-level facts were the tumor-versus-adjacent up-regulation of all three genes, the within-family correlations and the IGF2BP3–CDKN2A correlation, not any survival association. Mechanism-derived prognostic claims for this family in gastric cancer should be re-examined under prespecified, single-model designs before being used clinically.

---

## Table 1. Ledger of IGF2BP-family claims in gastric cancer (PubMed 2015–2026).

| Category | n | Direction-bearing studies | Representative claims (ref. no.) |
|---|---|---|---|
| IGF2BP1 mechanism studies with directional claim | **8** | **7 pro-oncogenic / 1 anti-oncogenic** (contradictory pair) | anti-oncogenic: Cancer Sci 2024 [13]; pro-oncogenic: [6–12] |
| IGF2BP2 mechanism studies with directional claim | **6** | pro-oncogenic (uniform) | [4,31–35] |
| IGF2BP3 mechanism studies with directional claim | **9** | pro-oncogenic (uniform) | e.g., "H19-PEG10/IGF2BP3 axis promotes gastric cancer progression" (PMID 29088808) [5]; "IGF2BP3 … potential oncogene … target of miR-34a" (PMID 28399871) [36]; all rows [5,36–43] |
| IGF2BP3 IHC/clinicopathological | 3 | expression-outcome descriptive | [45]; full rows in Table S1 |
| IGF2BP3 meta-analysis | 1 | prognostic meta | [44] |
| IGF2BP2 canine-model study (context) | 1 | — | Table S1 |
| IGF2BP3 context papers (non-directional) | 2 | — | Table S1 |
| m6A/other-context papers mentioning the family | 29 | — | [47–49] (full ledger in Table S1) |
| **Total ledger** | **59** | **23 directional mechanism claims: IGF2BP1 7 pro/1 anti, IGF2BP2 6 pro, IGF2BP3 9 pro** | full per-study ledger in Table S1 |

*Source: PubMed search and classification (2026-12-03; search strings and raw API returns in the public repository). Counting rule: mechanism studies (cell/animal/molecular-axis) that experimentally implicate the family member in a directional role, including upstream-axis studies — applied consistently across family members. Among the eight IGF2BP1 mechanism studies carrying an explicit directional claim, 7 are pro-oncogenic and 1 anti-oncogenic; the IGF2BP2 (n = 6) and IGF2BP3 (n = 9) mechanism claims are uniformly pro-oncogenic. Not counted: one IGF2BP2 polymorphism–outcome study (PMID 26115082 [50], not a mechanism experiment). The full 59-row ledger with per-study direction is Table S1.*

## Table 2. TCGA main arm (n = 369, 146 OS deaths; Cox, Efron; BH within prespecified family).

| Family | Gene | Representation | HR | 95% CI | p | q (family) |
|---|---|---|---|---|---|---|
| Median split, joint (primary) | IGF2BP1 | median split | 1.26 | 0.89–1.77 | 0.198 | 0.297 |
| Median split, joint (primary) | IGF2BP2 | median split | 0.79 | 0.56–1.10 | 0.161 | 0.297 |
| Median split, joint (primary) | IGF2BP3 | median split | 1.15 | 0.81–1.64 | 0.434 | 0.434 |
| Median split, single gene | IGF2BP1 | median split | 1.29 | 0.93–1.79 | 0.128 | 0.312 |
| Median split, single gene | IGF2BP2 | median split | 0.83 | 0.60–1.14 | 0.248 | 0.312 |
| Median split, single gene | IGF2BP3 | median split | 1.18 | 0.85–1.64 | 0.312 | 0.312 |
| Continuous per SD, joint | IGF2BP1 | per SD | 1.25 | 1.04–1.50 | 0.016 | **0.049** |
| Continuous per SD, joint | IGF2BP2 | per SD | 0.91 | 0.75–1.09 | 0.287 | 0.431 |
| Continuous per SD, joint | IGF2BP3 | per SD | 1.01 | 0.82–1.24 | 0.928 | 0.928 |

All models adjusted for age > 65, sex and stage III–IV. KM/log-rank (descriptive): OS — IGF2BP1 p = 0.081 (q = 0.244), IGF2BP2 p = 0.247, IGF2BP3 p = 0.428; PFI — IGF2BP1 p = 0.0060 (**q = 0.018**), IGF2BP2 p = 0.887, IGF2BP3 p = 0.996. RCS: non-linearity q ≥ 0.73 for all genes; overall association — IGF2BP1 LR 6.14 (2 df) p = 0.046 (q = 0.139), IGF2BP2 p = 0.541, IGF2BP3 p = 0.914. Lauren interaction: per-gene p = 0.46/0.78/0.50; joint 3-df p = 0.708.

## Table 3. External nine-test family (joint continuous three-gene model, per-cohort covariates; BH 9 tests).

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

| Dataset | IGF2BP1–2 r (q_P / q_S) | IGF2BP1–3 r (q_P / q_S) | IGF2BP2–3 r (q_P / q_S) |
|---|---|---|---|
| TCGA 369 | 0.27 (<0.001 / 2.8e-4) | 0.45 (<0.001 / 7.1e-17) | 0.34 (<0.001 / 1.5e-12) |
| GSE84437 433 | 0.35 (<0.001 / 1.8e-13) | 0.26 (<0.001 / 6.6e-9) | 0.40 (<0.001 / 3.7e-17) |
| ACRG 300 | 0.31 (<0.001 / 1.9e-6) | 0.44 (<0.001 / 1.4e-8) | 0.31 (<0.001 / 2.3e-8) |
| GSE15459 192 | 0.35 (<0.001 / 1.2e-5) | 0.33 (<0.001 / 1.7e-4) | 0.39 (<0.001 / 1.7e-6) |

r = Pearson correlation; q_P / q_S = BH-adjusted q for Pearson / Spearman. All 45-pair × 4-dataset values (both methods) in Supplementary Table S13.

## Figure legends

- **Figure 1.** Cohort assembly and audit flow, in four bands: data sources; TCGA-STAD cohort assembly (450 → 415 → 411 → 369); the TCGA analysis arm and the external re-estimation arm with the cross-cohort identity audit; and the descriptive/context analyses (co-expression, GSEA, tumor–adjacent direction, HPA IHC).
- **Figure 2.** Kaplan–Meier curves, TCGA median splits, unadjusted: (a) OS IGF2BP1/2/3 (prespecified family), (b) PFI IGF2BP1 (descriptive, not model-adjusted). Median-split cutoffs (log2 scale): IGF2BP1 3.4479, IGF2BP2 10.0841, IGF2BP3 8.0925. * = within-family BH q < 0.05 (PFI IGF2BP1 only).
- **Figure 3.** External nine-test forest plot: HR per SD with 95% CI per cohort/gene (joint three-gene continuous specification); single-gene sensitivity overlay. Filled squares, joint model; hollow circles, single-gene sensitivity.
- **Figure 4.** Co-expression heatmaps: 10-variable panel, four datasets, Pearson r primary (Spearman in Table S13); within-family correlations highlighted in green (significant in all four datasets under both methods).
- **Figure 5.** GSEA NES heatmap (three comparisons in rows, 50 Hallmark sets in columns): sign-normalized; FDR annotated for FDR < 0.25; no set passes FDR < 0.05 in any comparison; full numeric results in Table S12.

## Supplementary Materials

S1 full 59-paper claims ledger; S2 cohort accounting; S3 multiple-testing family map; S4 patient-identity audit (full distributions); S5 KM/log-rank (OS + PFI); S6 full coefficient tables; S7 RCS curves and statistics; S8 Lauren interaction; S9 GSE62254 scale note (verbatim depositor statement + discrepancy); S10 single-gene external sensitivity; S11 zero-OS sensitivity; S12 GSEA 150 rows; S13 co-expression 45 pairs × 4 datasets (Pearson + Spearman); S14 HPA per antibody; S15 patient-identity audit detail; S16 32-pair direction; S17 external KM descriptive curves; S18 IGF2BP distribution sanity checks; S19 software/version manifest; S20 expanded model (+Lauren +site); S21 Lauren-label/tissue-source-site decomposition of the boundary signal (post hoc descriptive); S23 record of dated deviations and corrections.

---

## References

1. Cancer Genome Atlas Research Network. Comprehensive molecular characterization of gastric adenocarcinoma. *Nature* **2014**, *513*, 202–209. https://doi.org/10.1038/nature13480
2. Liu, S.; Ma, Z.; Ji, B.; Zhu, J.; Yao, S.; Terai, S.; Tuo, B.; Li, T.; Liu, X. RNA-binding proteins as epithelial transcriptome orchestrators in gastric cancer: Immune-metabolic crosstalk and therapeutic vulnerability. *Int. J. Mol. Med.* **2026**, *57*, 156. https://doi.org/10.3892/ijmm.2026.5827
3. Pádua, D.; Mesquita, P.; Almeida, R. The Epitranscriptomic Landscape of Gastric Cancer Stem Cells: The Emerging Role of m(6)A RNA Modifications. *Cancers* **2025**, *17*, 3589. https://doi.org/10.3390/cancers17213589
4. Ouyang, J.; Li, J.; Li, D.; Jiang, J.; Hao, T.; Xia, Y.; Lu, X.; Zhang, C.; He, Y. IGF2BP2 Promotes Epithelial to Mesenchymal Transition and Metastasis through Stabilizing HMGA1 mRNA in Gastric Cancer. *Cancers* **2022**, *14*, 15381. https://doi.org/10.3390/cancers14215381
5. Ishii, S.; Yamashita, K.; Harada, H.; Ushiku, H.; Tanaka, T.; Nishizawa, N.; Yokoi, K.; Washio, M.; Ema, A.; Mieno, H.; et al. The H19-PEG10/IGF2BP3 axis promotes gastric cancer progression in patients with high lymph node ratios. *Oncotarget* **2017**, *8*, 74567–74581. https://doi.org/10.18632/oncotarget.20209
6. Luo, F.; Lin, K. N(6)-methyladenosine (m(6)A) reader IGF2BP1 accelerates gastric cancer aerobic glycolysis in c-Myc-dependent manner. *Exp. Cell Res.* **2022**, *417*, 113176. https://doi.org/10.1016/j.yexcr.2022.113176
7. Jiang, T.; Xia, Y.; Li, Y.; Lu, C.; Lin, J.; Shen, Y.; Lv, J.; Xie, L.; Gu, C.; Xu, Z.; et al. TRIM29 promotes antitumor immunity through enhancing IGF2BP1 ubiquitination and subsequent PD-L1 downregulation in gastric cancer. *Cancer Lett.* **2024**, *581*, 216510. https://doi.org/10.1016/j.canlet.2023.216510
8. Tang, B.; Bi, L.; Xu, Y.; Cao, L.; Li, X. N(6)-Methyladenosine (m(6)A) Reader IGF2BP1 Accelerates Gastric Cancer Development and Immune Escape by Targeting PD-L1. *Mol. Biotechnol.* **2024**, *66*, 2850–2859. https://doi.org/10.1007/s12033-023-00896-8
9. Chen, S.; Li, T.; Liu, D.; Liu, Y.; Long, Z.; Wu, Y.; Zhong, Y.; Zhao, J.; Wu, T.; He, W.; et al. Interaction of PHGDH with IGF2BP1 facilitates m6A-dependent stabilization of TCF7L2 mRNA to confer multidrug resistance in gastric cancer. *Oncogene* **2025**, *44*, 2064–2077. https://doi.org/10.1038/s41388-025-03374-4
10. He, R.; Zhang, Y.; Liu, S.; Lin, X.; Lin, P.; Pan, X.; Lin, Y.; Zhu, G.; Ye, J.; Lin, X.; et al. Methylation-driven SOX18 nuclear translocation by IGF2BP1-stabilized METTL21A promotes lymphatic metastasis in gastric cancer. *Oncogene* **2026**, *45*, 4954–4971. https://doi.org/10.1038/s41388-026-04013-2
11. Ning, J.; Guan, X.; Hao, X.; Zhang, J.; Li, D.; Xiong, Y.; Zhang, W.; Han, X.; Lang, Y.; Zhou, M.; et al. Helicobacter pylori-Induced Persistent IGF2BP1 Activation Promotes Ferroptosis Resistance in Gastric Tumorigenesis. *Adv. Sci.* **2026**, *13*, e77677. https://doi.org/10.1002/advs.77677
12. Sun, Y.; Ge, Y.; Xia, Z.; Guo, C.; Zhang, J.; Wang, Z.; Wang, Z. CircNF1 promotes gastric cancer metastasis by stabilizing HMGA2 mRNA through IGF2BP1 interaction. *Front. Immunol.* **2026**, *17*, 1767319. https://doi.org/10.3389/fimmu.2026.1767319
13. Ding, N.; Cao, G.; Wang, Z.; Xu, S.; Chen, W. Tumor suppressive function of IGF2BP1 in gastric cancer through decreasing MYC. *Cancer Sci.* **2024**, *115*, 427–438. https://doi.org/10.1111/cas.16047
14. Kim, M.-C.; Park, Y.-M.; An, J.-H.; Lee, Y.; Lee, J.-C.; Jung, S.-J.; Lee, J.-H. IGF2BP Family Expression and Survival in Lung Adenocarcinoma and Lung Squamous Cell Carcinoma. *Genes* **2026**, *17*, 1540. https://doi.org/10.3390/genes17121540
15. Goldman, M.J.; Craft, B.; Hastie, M.; Repečka, K.; McDade, F.; Kamath, A.; Banerjee, A.; Luo, Y.; Rogers, D.; Brooks, A.N.; et al. Visualizing and interpreting cancer genomics data via the Xena platform. *Nat. Biotechnol.* **2020**, *38*, 675–678. https://doi.org/10.1038/s41587-020-0092-7
16. Cerami, E.; Gao, J.; Dogrusoz, U.; Gross, B.E.; Sumer, S.O.; Aksoy, B.A.; Jacobsen, A.; Byrne, C.J.; Heuer, M.L.; Larsson, E.; et al. The cBio cancer genomics portal: An open platform for exploring multidimensional cancer genomics data. *Cancer Discov.* **2012**, *2*, 401–404. https://doi.org/10.1158/2159-8290.CD-12-0095
17. Harrell, F.E., Jr.; Lee, K.L.; Mark, D.B. Multivariable prognostic models: Issues in developing models, evaluating assumptions and adequacy, and measuring and reducing errors. *Stat. Med.* **1996**, *15*, 361–387. https://doi.org/10.1002/(SICI)1097-0258(19960229)15:4<361::AID-SIM168>3.0.CO;2-4
18. Davidson-Pilon, C. lifelines: Survival analysis in Python. *J. Open Source Softw.* **2019**, *4*, 1317. https://doi.org/10.21105/joss.01317
19. Benjamini, Y.; Hochberg, Y. Controlling the false discovery rate: A practical and powerful approach to multiple testing. *J. R. Stat. Soc. B* **1995**, *57*, 289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x
20. Cheong, J.-H.; Yang, H.-K.; Kim, H.; Kim, W.H.; Kim, Y.-W.; Kook, M.-C.; Park, Y.-K.; Kim, H.-H.; Lee, H.S.; Lee, K.-H.; et al. Predictive test for chemotherapy response in resectable gastric cancer: A multi-cohort, retrospective analysis. *Lancet Oncol.* **2018**, *19*, 629–638. https://doi.org/10.1016/S1470-2045(18)30108-6
21. Gene Expression Omnibus. GSE84437: Gastric cancer gene expression data (Illumina HumanHT-12 v3) [Data set]. Available online: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84437 (accessed on 30 December 2026).
22. Cristescu, R.; Lee, J.; Nebozhyn, M.; Kim, K.M.; Ting, J.C.; Wong, S.S.; Liu, J.; Yue, Y.G.; Wang, J.; Yu, K.; et al. Molecular analysis of gastric cancer identifies subtypes associated with distinct clinical outcomes. *Nat. Med.* **2015**, *21*, 449–456. https://doi.org/10.1038/nm.3850
23. Gene Expression Omnibus. GSE62254: ACRG gastric cancer cohort (Affymetrix U133Plus2) [Data set]. Available online: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62254 (accessed on 30 December 2026).
24. Ooi, C.H.; Ivanova, T.; Wu, J.; Lee, M.; Tan, I.B.; Tao, J.; Ward, L.; Koo, J.H.; Gopalakrishnan, V.; Zhu, Y.; et al. Oncogenic pathway combinations predict clinical prognosis in gastric cancer. *PLoS Genet.* **2009**, *5*, e1000676. https://doi.org/10.1371/journal.pgen.1000676
25. Gene Expression Omnibus. GSE15459: Gastric cancer gene expression profiles (Affymetrix U133Plus2) [Data set]. Available online: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15459 (accessed on 30 December 2026).
26. Subramanian, A.; Tamayo, P.; Mootha, V.K.; Mukherjee, S.; Ebert, B.L.; Gillette, M.A.; Paulovich, A.; Pomeroy, S.L.; Golub, T.R.; Lander, E.S.; et al. Gene set enrichment analysis: A knowledge-based approach for interpreting genome-wide expression profiles. *Proc. Natl. Acad. Sci. USA* **2005**, *102*, 15545–15550. https://doi.org/10.1073/pnas.0506580102
27. Liberzon, A.; Birger, C.; Thorvaldsdóttir, H.; Ghandi, M.; Mesirov, J.P.; Tamayo, P. The Molecular Signatures Database (MSigDB) hallmark gene set collection. *Cell Syst.* **2015**, *1*, 417–425. https://doi.org/10.1016/j.cels.2015.12.004
28. Fang, Z.; Liu, X.; Peltz, G. GSEApy: A comprehensive package for performing gene set enrichment analysis in Python. *Bioinformatics* **2023**, *39*, btac757. https://doi.org/10.1093/bioinformatics/btac757
29. Uhlén, M.; Fagerberg, L.; Hallström, B.M.; Lindskog, C.; Oksvold, P.; Mardinoglu, A.; Sivertsson, Å.; Kampf, C.; Sjöstedt, E.; Asplund, A.; et al. Tissue-based map of the human proteome. *Science* **2015**, *347*, 1260419. https://doi.org/10.1126/science.1260419
30. Human Protein Atlas. Tissue and cell protein expression, version 26.0 [Data set]. Available online: https://www.proteinatlas.org (accessed on 30 December 2026).
31. Liu, D.; Xia, A.D.; Wu, L.P.; Li, S.; Zhang, K.; Chen, D. IGF2BP2 promotes gastric cancer progression by regulating the IGF1R-RhoA-ROCK signaling pathway. *Cell. Signal.* **2022**, *94*, 110313. https://doi.org/10.1016/j.cellsig.2022.110313
32. Li, Y.; Wang, Z.; Gao, P.; Cao, D.; Dong, R.; Zhu, M.; Fei, Y.; Zuo, X.; Cai, J. CircRHBDD1 promotes immune escape via IGF2BP2/PD-L1 signaling and acts as a nanotherapeutic target in gastric cancer. *J. Transl. Med.* **2024**, *22*, 704. https://doi.org/10.1186/s12967-024-05498-9
33. Zhang, Q.; Liu, X.; Chen, Y.; Wang, R.; Zhao, S.; Tian, Y.; Li, S.; Liu, X. IGF2BP2 regulates gastric cancer radiotherapy resistance through HIF1α-mediated glycolysis. *Front. Oncol.* **2025**, *15*, 1512177. https://doi.org/10.3389/fonc.2025.1512177
34. Cai, X.; Li, X.; Zhang, M.; Dong, Z.; Weng, Y.; Yu, W. RBM15 promotes lipogenesis and malignancy in gastric cancer by regulating N6-Methyladenosine modification of ACLY mRNA in an IGF2BP2-dependent manner. *Biochim. Biophys. Acta Mol. Cell Biol. Lipids* **2025**, *1870*, 159580. https://doi.org/10.1016/j.bbalip.2024.159580
35. Du, J.; Li, L.; Chen, B.; Chen, Y.; Wang, Q.; Ma, J. Transcriptional and post-transcriptional convergence of HES1 and IGF2BP2 sustains CSF2-dependent metabolic adaptability in gastric Cancer. *Cell. Signal.* **2026**, *138*, 112234. https://doi.org/10.1016/j.cellsig.2025.112234
36. Zhou, Y.; Huang, T.; Siu, H.L.; Wong, C.C.; Dong, Y.; Wu, F.; Zhang, B.; Wu, W.K.; Cheng, A.S.; Yu, J.; et al. IGF2BP3 functions as a potential oncogene and is a crucial target of miR-34a in gastric carcinogenesis. *Mol. Cancer* **2017**, *16*, 77. https://doi.org/10.1186/s12943-017-0647-2
37. Zhang, J.; Ding, F.; Jiao, D.; Li, Q.; Ma, H. The Aberrant Expression of MicroRNA-125a-5p/IGF2BP3 Axis in Advanced Gastric Cancer and Its Clinical Relevance. *Technol. Cancer Res. Treat.* **2020**, *19*, 1533033820917332. https://doi.org/10.1177/1533033820917332
38. Lin, K.; Lin, X.; Luo, F. IGF2BP3 boosts lactate generation to accelerate gastric cancer immune evasion. *Apoptosis* **2024**, *29*, 2147–2160. https://doi.org/10.1007/s10495-024-02020-w
39. Ma, J.; Wang, L.; Liu, T.; Yang, R.; Chen, Y. ARPC1B promotes gastric cancer tumorigenesis via IGF2BP3-mediated stabilization of HK2 mRNA and glycolytic reprogramming. *Eur. J. Med. Res.* **2026**, *31*, 573. https://doi.org/10.1186/s40001-026-04087-4
40. Yang, Y.; Ye, H.; Qin, S.; Lin, M.; Liu, Y.; Li, X. M6A reader IGF2BP3 stabili1zes [sic] SLC7A11 to antagonize ferroptosis and promote gastric tumorigenesis. *Cell. Signal.* **2026**, *139*, 112295. https://doi.org/10.1016/j.cellsig.2025.112295
41. Yu, T.; Ran, L.; Zhao, H.; Yin, P.; Li, W.; Lin, J.; Mao, H.; Cai, D.; Ma, Q.; Pan, X.; et al. Circular RNA circ-TNPO3 suppresses metastasis of GC by acting as a protein decoy for IGF2BP3 to regulate the expression of MYC and SNAIL. *Mol. Ther. Nucleic Acids* **2021**, *26*, 649–664. https://doi.org/10.1016/j.omtn.2021.08.029
42. Zhu, X.; Chen, H.; Xu, K.; Liu, Y.; Li, H.; Sang, Y.; Zhao, Y.; Liu, X.; Wang, X.; Cui, X.; et al. RBM15 Enhances 5-Fluorouracil Drug Sensitivity and Suppresses Gastric Cancer Progression by Modulating N6-Methyladenosine Modification of ECT2-Dependent IGF2BP3. *Research* **2026**, *9*, 1108. https://doi.org/10.34133/research.1108
43. Ge, L.; Rui, Y.; Wang, C.; Wu, Y.; Wang, H.; Wang, J. The RNA m(6)A reader IGF2BP3 regulates NFAT1/IRF1 axis-mediated anti-tumor activity in gastric cancer. *Cell Death Dis.* **2024**, *15*, 192. https://doi.org/10.1038/s41419-024-06566-0
44. Chen, L.; Xie, Y.; Li, X.; Gu, L.; Gao, Y.; Tang, L.; Chen, J.; Zhang, X. Prognostic value of high IMP3 expression in solid tumors: A meta-analysis. *Onco. Targets Ther.* **2017**, *10*, 2849–2863. https://doi.org/10.2147/OTT.S128810
45. Lee, D.; Yu, E.J.; Ham, I.H.; Hur, H. Clinicopathological Implication of Insulin-like Growth Factor-II mRNA-Binding Protein 3 (IMP3) Expression in Gastric Cancer. *Anticancer Res.* **2017**, *37*, 135–142.
46. Royston, P.; Altman, D.G.; Sauerbrei, W. Dichotomizing continuous predictors in multiple regression: A bad idea. *Stat. Med.* **2006**, *25*, 127–141. https://doi.org/10.1002/sim.2331
47. Liang, Y.; Zhang, C.; Dai, D.Q. Identification of DNA methylation-regulated differentially-expressed genes and related pathways using Illumina 450K BeadChip and bioinformatic analysis in gastric cancer. *Pathol. Res. Pract.* **2019**, *215*, 152570. https://doi.org/10.1016/j.prp.2019.152570
48. Tsuruta, S.; Ohishi, Y.; Fujiwara, M.; Ihara, E.; Ogawa, Y.; Oki, E.; Nakamura, M.; Oda, Y. Gastric hepatoid adenocarcinomas are a genetically heterogenous group; most tumors show chromosomal instability, but MSI tumors do exist. *Hum. Pathol.* **2019**, *88*, 27–38. https://doi.org/10.1016/j.humpath.2019.03.006
49. Xiao, J.; Lin, L.; Luo, D.; Shi, L.; Chen, W.; Fan, H.; Li, Z.; Ma, X.; Ni, P.; Yang, L.; et al. Long noncoding RNA TRPM2-AS acts as a microRNA sponge of miR-612 to promote gastric cancer progression and radioresistance. *Oncogenesis* **2020**, *9*, 29. https://doi.org/10.1038/s41389-020-0215-2
50. Liu, X.; Chen, Z.; Zhao, X.; Huang, M.; Wang, C.; Peng, W.; Yin, J.; Li, J.; He, G.; Li, X.; et al. Effects of IGF2BP2, KCNQ1 and GCKR polymorphisms on clinical outcome in metastatic gastric cancer treated with EOF regimen. *Pharmacogenomics* **2015**, *16*, 959–970. https://doi.org/10.2217/pgs.15.49


---

## [To be completed before submission]

- Author list, contributions, funding, data availability (repository + OSF), AI-assistance statement per MDPI policy
- Cover letter: preregistration (OSF x8rn3), negative-result framing, journal-fit paragraph
