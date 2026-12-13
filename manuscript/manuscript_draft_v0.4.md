# Robustness Audit of IGF2BP1/2/3–Overall Survival Associations in Gastric Adenocarcinoma: A Preregistered Reanalysis Across Representation Forms and Three Non-Overlapping Cohorts

**Working draft v0.4 — 2026-12-13**（v0.3→v0.4：文体改写 = 成稿 v0.3 审查「叙事结构与论证方式」诊断的最小路径；数字零改动；键引用制）

**[Author/affiliation placeholders — to be filled]**

---

## Abstract

The insulin-like growth factor 2 mRNA-binding proteins (IGF2BP1/2/3) are oncofetal m6A-reader proteins with repeatedly reported oncogenic roles in gastric cancer; their prognostic implications have not been tested under a single prespecified model. A preregistered robustness audit of the IGF2BP1/2/3 tumor-mRNA association with overall survival was performed in gastric adenocarcinoma. In TCGA-STAD (369 patients, 146 deaths; Cox models adjusted for age, sex and stage; Benjamini–Hochberg families locked before fitting), no median-split marker passed the primary family (all q ≥ 0.29). The continuous IGF2BP1 score passed the prespecified family at the boundary (HR 1.25 per SD, 95% CI 1.04–1.50, q = 0.049) but was not replicated in three non-overlapping gastric-cancer cohorts (nine gene tests; the only BH-passing external association involved IGF2BP2 in ACRG, HR 1.34, q = 0.040) and was confined to the TCGA patients without Lauren labels. In matched tumor–adjacent pairs all three genes were upregulated, and within-family mRNA correlations were the only transcript-level pattern replicating across four cohorts (ρ 0.21–0.45). In the Human Protein Atlas, IGF2BP2 was the only family member with consistently detectable (high/medium) protein. Prognostic signals in this family are gene-, cohort- and model-form–dependent; what replicates is the tumor–normal expression direction and within-family covariation, not a survival association.

**Keywords:** IGF2BP1; IGF2BP2; IGF2BP3; IMP3; gastric adenocarcinoma; overall survival; preregistration; robustness audit; TCGA; m6A

---

## 1. Introduction

Gastric cancer remains one of the leading causes of cancer death worldwide. Its molecular heterogeneity — chromosomal instability, microsatellite instability, Epstein–Barr virus and genomic-stable subtypes — translates into heterogeneous prognosis even within stage-matched cohorts [1]. Much of this heterogeneity is organized at the post-transcriptional level. RNA-binding proteins and N6-methyladenosine (m6A) readers determine which transcripts are stabilized, translated and exported, and several of these regulators act as epithelial transcriptome orchestrators in gastric cancer, coupling immune-metabolic states to therapeutic vulnerability [2]. The insulin-like growth factor 2 mRNA-binding protein family (IGF2BP1/IMP1, IGF2BP2/IMP2, IGF2BP3/IMP3) sits at the center of this layer. The three proteins are oncofetal m6A readers: they recognize distinct target transcripts through their RNA-recognition domains and determine transcript stability, translation and localization [3]. They are barely detectable in most adult tissues, re-expressed at high levels in embryogenesis and in cancer, and in gastric cancer the epitranscriptomic landscape is increasingly described in their terms [3]. Which of their target programs matter clinically remains contested.

What the mechanism literature says about this family in gastric cancer is not one story but two. A PubMed search (2015–2026, Table 1) returned 60 claims papers touching the family. Among the mechanism studies that carry an explicit directional claim, the IGF2BP2 and IGF2BP3 literature is uniformly pro-oncogenic [4–5]: each gene is reported to promote progression, immune escape or metabolic rewiring. IGF2BP1 splits exactly in half against itself. Seven studies describe pro-oncogenic effects [6–12], and one describes tumor suppression through MYC degradation [13]. If any of these reports were read as a prognostic prediction, the two camps predict opposite survival gradients for the same gene. These predictions have never been tested as predictions. Published prognostic statements for the family come from heterogeneous cohorts, heterogeneous model forms and heterogeneous expression representations, usually without multiple-testing control, so the field cannot currently tell whether the directional claims survive translation to the population level.

We therefore conducted a preregistered robustness audit. Following the design of a recent robustness audit in lung adenocarcinoma [14], we asked a single prespecified question: does the IGF2BP1/2/3 tumor-mRNA level associate with overall survival in gastric adenocarcinoma under one locked model? We then stress-tested whatever signal emerged for representation dependence, cohort dependence and analytic-form dependence. We froze the analysis plan in a public repository and registered it before model fitting, and every amendment is dated and justified by data availability rather than by results (Section 2.11). The audit returned one boundary-level signal whose eventual explanation — a sample-composition effect rather than a biological one — became the most instructive result of the exercise.

---

## 2. Materials and Methods

### 2.1. Data sources, cohort assembly and accounting

We obtained the primary expression data from the UCSC Xena cohort TCGA.STAD.sampleMap/HiSeqV2 [15] (downloaded 2026-12-03; 24,621,812 bytes, MD5 69fc1900e286351bd54e431b556d7bca; 20,530 gene rows; 415 primary-tumor (-01) and 35 adjacent-normal (-11) samples; values are log2(normalized count + 1) and were used as stored without re-transformation, per the frozen scale clause). We executed a five-point machine check (byte count, gzip integrity, header composition, overlap with the GDC manifest, MD5) before any analysis. We assembled the TCGA clinical cohort as follows: 450 Xena expression columns → 415 primary-tumor samples → intersection with the GDC manifest of 412 primary tumors = 411 patients → complete clinical covariates (age, sex, stage, OS time and event) = 369 patients (146 OS events; 124 PFI events). Every filtering step is recorded in the cohort accounting file (Supplementary Table S2). We took Lauren classification from cBioPortal stad_tcga_pub [16] (Nature 2014 release): 284 of 412 patients labeled (Intestinal 196, Diffuse 69, Mixed 19); coverage in the analysis cohort was 234/369 = 63.4%, below the prespecified 80% threshold, so the plan's interaction-only branch was locked automatically: Lauren enters only as an interaction-test family, not as a stratifying primary model.

The ever-smoking covariate specified in the frozen plan was removed in the first dated amendment (2026-12-05, public repository commit e5b48d6, message marked "BEFORE any model fitting"): we found the smoking-history field empty for all STAD patients in all three canonical sources (PanCanAtlas follow-up 0/369, GDC demographic 0/412, no column in the CDR). No other covariate changed.

### 2.2. Outcomes, covariates and expression representation

We took overall survival (OS) time (days) and vital status from the TCGA clinical data resource; progression-free interval (PFI) was analyzed by Kaplan–Meier/log-rank only (descriptive, no adjusted PFI model, per plan). Covariates for all TCGA models: age > 65 years, sex, stage III–IV. We represented expression in three prespecified forms: median-split (dichotomized at the cohort median, primary model), continuous per-SD z-score, and three-knot restricted-cubic-spline shape checks (RCS; Harrell basis [17]; knots at the 10th/50th/90th percentiles; non-linearity tested against the linear model at 1 df and overall association tested against the no-gene model at 2 df).

### 2.3. Model ladder and multiple-testing families

We fitted all Cox models with Efron handling of ties (lifelines 0.30.3) [18]. The prespecified families were: (i) the primary family — the three IGF2BP median-split indicators entered simultaneously with the covariates (3 tests, Benjamini–Hochberg (BH) within family [19]); (ii) single-gene median-split models, each gene alone with covariates (3 tests, BH); (iii) continuous per-SD models, each gene as a continuous score with the other two genes held linear in the model (3 tests, BH); (iv) KM/log-rank for OS (3) and for PFI (3); (v) RCS non-linearity (3) and RCS overall association (3); (vi) Lauren interaction (3 single-interaction tests plus one joint 3-df test); (vii) external re-estimation family (9 tests; Section 2.4); (viii) the plan's expanded model — median-split (3) and continuous (3) versions with Lauren and four-level ICD-O-3 site added to the covariates, Lauren-labeled subset (Section 3.5); (ix) co-expression, one BH family per dataset; (x) GSEA, FDR within comparison. We locked the non-estimability rule (a model that fails to converge contributes p = 1 to its family denominator) before fitting; it was never triggered.

### 2.4. External cohorts and the nine-test family

We obtained three non-overlapping gastric-cancer cohorts with OS before any external model was fitted (independence is defined as non-overlapping patients; Section 2.5; rule: a cohort enters the family if and only if its OS table is actually retrieved and field-verified first). GSE84437 [20] (Illumina HumanHT-12 v3; 433 unique tumor patients after removing 50 samples of the [III] sub-series that carry no survival fields; OS in months in the series-matrix characteristics; covariates age, sex, pT (T3/T4 vs other) and pN (N-positive vs N0)). GSE62254/ACRG [21] (Affymetrix U133Plus2; 300 patients; OS and censoring from the Cristescu 2015 supplementary tables using the authors' censoring definition; covariates age, sex, stage III–IV). GSE15459 [22] (Affymetrix U133Plus2; 200 expression columns of which 8 marked [EXCLUDED] by the GEO depositors were removed; 192 patients matched to the outcome spreadsheet; covariates age, sex, stage III–IV). Transformations followed the frozen scale clause: log2(x + 1) for GSE84437 and GSE15459 (linear-range raw values), stored scale unchanged for GSE62254 (the IGF2BP genes span 0.99–2.69 in the committed analysis matrix; the depositor statement "RMA with Affymetrix Power Tools" implies a log2-scale range of ~0–16, inconsistent with these values — verbatim statement and discrepancy flagged in Supplementary Note S9). We built gene-level matrices by probe-to-gene remapping from the platform annotation files (median collapse; multi-mapping probes discarded). Because the scale of GSE62254 could not be resolved, we performed all cross-cohort expression analyses rank-invariantly (Spearman) or on per-cohort standardized values, and the nine-test family used per-cohort z-standardization.

We re-estimated each IGF2BP gene's continuous per-SD effect in each cohort under the prespecified joint specification — the three standardized genes entered simultaneously, with cohort-specific covariates (Section 2.3) — matching the external model of the audit design we follow. We also ran a single-gene sensitivity version for the supplementary materials. Because both Yonsei cohorts originate from the same institution, we audited cross-cohort patient overlap between GSE84437 and ACRG by expression-profile identity correlation (Section 2.5).

### 2.5. Cross-cohort patient-identity audit

We z-scored the genes common to two cohorts within each cohort (GSE84437 × GSE84433: 19,569 genes; GSE84437 × ACRG: 17,175 genes after removing 9,959 genes with missing values in GSE84437), centered and normalized the sample vectors, and computed all pairwise Pearson correlations. As a positive control, GSE84433 (the [II] sub-series of GSE84437, same platform and same patients) was correlated against GSE84437; we set a median best-match r ≥ 0.95 before the cross-platform comparison as the threshold demonstrating that the method can recognize identical patients.

### 2.6. Co-expression panel

We assembled a nine-variable panel — IGF2BP1, IGF2BP2, IGF2BP3, MYC, ERBB2 (HER2), FGFR2, CDKN2A, SOX2, TP53 — plus age in each of the four datasets (TCGA, GSE84437, GSE62254/ACRG, GSE15459), yielding 45 variable pairs per dataset (the analysis plan's original count of "36 pairs" was a combinatorial miscount of ten variables, corrected with a dated note in the plan). We prespecified Pearson correlation as the primary method and reported Spearman correlation alongside as a declared sensitivity because the GSE62254 measurement scale is unresolved (rank-invariant argument). The Benjamini–Hochberg correction was applied within each dataset family (45 tests).

### 2.7. Gene set enrichment analysis

We restricted GSEA to TCGA: three comparisons (IGF2BP1/2/3 median-split high versus low; 184/185 samples per split) against the 50 MSigDB Hallmark gene sets (h.all.v2024.1.Hs.symbols.gmt) [23–24], 1000 phenotype permutations, fixed seed (20261206), signal-to-noise ranking metric, FDR computed within each comparison. Because the phenotype label order that gseapy [25] derives from first occurrence put the "low" group first in all three comparisons, we sign-normalized the enrichment scores after fitting (recorded per row in the output, column nes_sign_normalized), so that a positive normalized enrichment score (NES) always denotes enrichment in the IGF2BP-high group. Our implementation (gseapy 1.3.2) differs from the audit design we follow in the gseapy version (1.3.2 here versus 1.3.1 there), the size filters applied (10–1000 here versus 15–500; all 50 Hallmark sets span 31–200 genes, so no set was affected) and the Hallmark release (2024.1 here versus 2026.1 there); all three differences are stated here for transparency. We report all 150 result rows in Supplementary Table S12.

### 2.8. Human Protein Atlas

We recorded gastric-cancer immunohistochemistry for IGF2BP1/2/3 per antibody (IGF2BP1: HPA021367, HPA062273; IGF2BP2: HPA035145, CAB017126; IGF2BP3: HPA076951) from the Human Protein Atlas [26] (version 26.0), including staining counts (high/medium/low/not detected per patient). We report HPA protein evidence descriptively alongside the survival results and do not interpret it as mechanistic corroboration.

### 2.9. Multiple-testing map

The complete family map (Supplementary Table S3) mirrors the frozen analysis plan; we executed the expanded model (+Lauren +site) after the primary analyses upon confirming site-field availability (Section 2.11). Five analyses were added after peer review of the execution packages as descriptive attachments and do not belong to any prespecified family — the expression-profile identity audit, the 32-pair tumor–adjacent direction test, the single-gene external sensitivity, the zero-OS sensitivity and the Lauren-label/tissue-source-site decomposition of the boundary signal (Supplementary Tables S4, S16, S10, S11 and S21); the audit design we follow reports analogous descriptive additions.

### 2.10. Software and reproducibility

We worked in Python 3.12 (pandas, numpy, scipy, lifelines 0.30.3, gseapy 1.3.2). Every download script performs byte-count and MD5 assertions before analysis; every analysis script is versioned in the public repository; every headline number in this paper has a one-command reproduction entry in the repository VERIFY file.

### 2.11. Preregistration, plan amendments and use of generative AI

We froze the analysis plan (v1.2, 2026-12-03) in the public repository before any outcome model was fitted, and registered it at OSF (https://osf.io/x8rn3) on 2026-12-06, still before any external-cohort model was fitted. Two dated amendments exist, both triggered by data availability and neither by results: the first (removal of the ever-smoking covariate, unobtainable for STAD in all three canonical sources) and the second (the plan's combinatorial correction, 36 → 45 co-expression pairs; 10 variables, C(10,2) = 45). A third dated entry (2026-12-07) records that the plan's expanded model (+Lauren +site) was executed after the primary analyses, upon confirming that the site field is fully populated in the clinical data resource (ICD-O-3 site, 369/369) — the model specification was not changed relative to the frozen plan, and we report the results in Section 3.5 and Supplementary Table S20 regardless of outcome. A post-review descriptive decomposition of the boundary signal by Lauren-label status and tissue source site was added as Supplementary Table S21 after the second review round; it belongs to no prespecified family. The repository commit chain preserves the full sequence. **Use of generative AI:** During the preparation of this work, the authors used Hermes Agent (Nous Research; GLM model) for analysis-code generation, independent statistical re-computation and manuscript drafting/editing. All analyses followed the preregistered plan; the authors reviewed and verified all outputs and take full responsibility for the content.

---

## 3. Results

### 3.1. Cohort assembly and accounting

We assembled a TCGA analysis cohort of 369 patients (146 OS deaths, 124 PFI events); the median age, sex and stage distributions and the full 450 → 415 → 411 → 369 accounting chain are given in Supplementary Table S2. Lauren labels covered 63.4% of the cohort (156 intestinal, 59 diffuse, 19 mixed), and tumor site was recorded for all 369 patients (cardia 87, fundus/body 136, antrum/distal 135, NOS/other 11). The external cohorts comprised 433 (209 deaths), 300 (148 deaths) and 192 (95 deaths) patients for GSE84437, ACRG and GSE15459, respectively; all covariate fields were complete in all three cohorts.

### 3.2. Association of IGF2BP1/2/3 with overall survival in TCGA-STAD

In unadjusted Kaplan–Meier analysis, the IGF2BP1 median-split OS curves separated early during follow-up and converged thereafter, and neither the IGF2BP2 nor the IGF2BP3 split produced a visible separation (Figure 2a); the corresponding log-rank tests were all null (IGF2BP1 p = 0.081, q = 0.244; IGF2BP2 p = 0.247; IGF2BP3 p = 0.428). In the same unadjusted comparison, high IGF2BP1 expression trended toward worse OS while high IGF2BP2 trended toward better OS — directions consistent with the pro-oncogenic and passive readings, respectively, but far from significant. We then fitted the primary family — the three median-split indicators entered simultaneously with age, sex and stage — and no IGF2BP gene was associated with OS: IGF2BP1 HR 1.26 (95% CI 0.89–1.77, p = 0.198, q = 0.297); IGF2BP2 HR 0.79 (0.56–1.10, p = 0.161, q = 0.297); IGF2BP3 HR 1.15 (0.81–1.64, p = 0.434, q = 0.434) (Table 2). We show the single-gene and continuous representations alongside in Table 2 to expose representation dependence within the same data: the continuous IGF2BP1 score passed the prespecified family at the boundary (HR 1.25 per SD, 95% CI 1.04–1.50, p = 0.016, q = 0.049), the only family member to do so in the TCGA arm. Restricted-cubic-spline models showed no departure from linearity for any gene (non-linearity q ≥ 0.73), and the overall RCS association of IGF2BP1 was nominal only (LR 6.14, 2 df, p = 0.046, q = 0.139).

### 3.3. Progression-free interval

In unadjusted Kaplan–Meier analysis of progression-free interval, the IGF2BP1 median-split curves separated early and remained separated through the end of follow-up (Figure 2b): 73 of 184 high-expression patients progressed or died versus 51 of 185 low-expression patients. The log-rank test reached the prespecified family threshold (p = 0.0060, q = 0.018), while OS did not (p = 0.081, q = 0.244); the IGF2BP2 and IGF2BP3 splits were null for both endpoints (Supplementary Table S5).

### 3.4. Interaction with Lauren classification

Lauren classification was available for 234 patients (156 intestinal, 59 diffuse, 19 mixed; 71 events), a coverage level that the frozen plan had anticipated by prespecifying Lauren as an interaction test rather than a stratifying variable. We tested whether the IGF2BP–OS association differs between the histological subtypes. No gene-by-Lauren interaction was significant (per-gene p = 0.46/0.78/0.50; joint 3-df likelihood ratio 1.39, p = 0.708, n = 215). We therefore treated Lauren as a covariate in the expanded model (Section 3.5) rather than as a stratifying variable.

### 3.5. Expanded model (+Lauren +site) and decomposition of the boundary signal

We fitted the plan's expanded specification — the three-gene joint model with Lauren and four-level ICD-O-3 topography added to the covariates — on the Lauren-labeled complete-case subset (n = 234, 83 events; site filled 369/369: cardia 87, fundus/body 136, antrum/distal 135, NOS/other 11) after the primary analyses (Section 2.11). No gene passed BH in either representation (median-split IGF2BP1 HR 0.84, 95% CI 0.51–1.38, q = 0.72; continuous IGF2BP1 HR 1.09, 95% CI 0.83–1.43, q = 0.73; all six tests null, Supplementary Table S20). On the Lauren-labeled subset, the continuous IGF2BP1 estimate was already null before any Lauren or topography adjustment (HR 1.11, 95% CI 0.85–1.44); adding Lauren gave 1.12 (0.86–1.47) and adding topography 1.09 (0.83–1.43). The boundary signal was instead concentrated in the 135 patients without Lauren labels (HR 1.50, 95% CI 1.14–1.98), 60 of whom came from a single tissue source site (TCGA-VQ); excluding that site (n = 309) gave HR 1.21, 95% CI 0.97–1.50, p = 0.089. The continuous IGF2BP1 estimate is therefore unstable to sample composition rather than attenuated by covariate adjustment (Supplementary Tables S20/S21).

### 3.6. External re-estimation in three non-overlapping cohorts

We re-estimated all nine gene effects under the prespecified joint specification (the three standardized genes entered simultaneously with cohort-specific covariates). In the Yonsei cohort every estimate hovered near unity (HR 0.96–1.08 per SD, all p ≥ 0.30) — three mechanisms studies' worth of directional expectation, and nothing moved. Exactly one test passed BH: in ACRG, higher IGF2BP2 associated with worse OS (HR 1.34 per SD, 95% CI 1.10–1.65, p = 0.0044, q = 0.040). IGF2BP3 in ACRG was nominal (HR 1.24, p = 0.020, q = 0.088), as was IGF2BP3 in GSE15459 (HR 1.22, p = 0.082, q = 0.246). IGF2BP1 was null in all three external cohorts (HR 0.96, 0.86 and 1.14; all q ≥ 0.38) — the TCGA continuous IGF2BP1 signal (q = 0.049) did not replicate, and in ACRG the IGF2BP1 estimate changed direction upon joint adjustment (single-gene 1.06 versus joint 0.86), a within-paper example of conditional-estimate instability (Figure 3; Table 3). Sensitivity analyses (single-gene specification; exclusion of the three OS = 0 perioperative deaths in GSE84437 and GSE15459) changed no hazard ratio by more than 1% (Supplementary Tables S10/S11), and the ACRG signal was not driven by the three expression-outlier samples identified in the identity audit.

### 3.7. Patient-identity audit and tumor–adjacent direction

We audited patient overlap by expression-profile correlation. The audit behaved as designed: every GSE84433 sample matched a GSE84437 sample with r ≥ 0.97 (median 0.99), whereas all 129,900 cross-platform GSE84437 × ACRG pairs ranged from −0.5 to 0.64 (99.9th percentile 0.42), and among the 5,805 sex- and age-consistent pairs the maximum was 0.49 with only three pairs beyond the cross-platform 99.9th percentile (random expectation 5.8). The two Yonsei cohorts are therefore treated as same-institution, non-overlapping-patient, different-platform cohorts, and GSE15459 remains the only institution-independent replication arm (Supplementary Note S4). In the 32 matched TCGA tumor–adjacent-normal pairs, all three genes were upregulated in tumors (IGF2BP1 25 up/7 down, median log2 difference +2.05; IGF2BP2 27/5, +1.86; IGF2BP3 30/2, +3.60; Wilcoxon p = 3.3 × 10⁻⁴, 3.1 × 10⁻⁶ and 4.1 × 10⁻⁸).

### 3.8. Co-expression across four datasets

We assembled the co-expression panel to ask whether the family behaves as a coordinated module and whether any partner gene tracks a family member across cohorts. Across the four datasets, the three within-family correlations (IGF2BP1–2, 1–3, 2–3) were significant under both the primary Pearson and the sensitivity Spearman analyses (ρ 0.21–0.45; all q ≤ 1.7 × 10⁻⁴) (Figure 4; Supplementary Table S13) — the only transcript-level pattern that replicated everywhere we looked. No partner-gene correlation replicated across cohorts: IGF2BP1–MYC was significant only in GSE84437 (ρ = 0.28; TCGA ρ = 0.01, ACRG ρ = 0.06, GSE15459 ρ = 0.03), and IGF2BP3–SOX2 only in TCGA and GSE84437 (ρ 0.15–0.18). The count of nominally significant pairs (q < 0.05, Pearson primary) was 18/25/13/12 in TCGA/84437/ACRG/15459; under Spearman, 21/23/15/11. MYC associations are transcript covariation, not protein-mechanism claims.

### 3.9. Gene set enrichment analysis

We asked whether the median splits leave a pathway-level footprint. In the NES heatmap, proliferation sets form the red cluster of the IGF2BP2 column — G2M_CHECKPOINT (NES +1.88, FDR 0.092), E2F_TARGETS (+1.82, FDR 0.067), MYC_TARGETS_V2 (+1.74, FDR 0.082) — while interferon-alpha/gamma response sits at the blue end of the IGF2BP1 column (NES −1.82/−1.72, FDR 0.17), and the IGF2BP3 column shows the same proliferation tendency at weaker evidence (Figure 5). No set passed FDR < 0.05 in any comparison; we report all 150 rows in Supplementary Table S12.

### 3.10. HPA protein correlates

In the Human Protein Atlas (version 26.0), gastric-cancer IHC showed no high/medium staining for IGF2BP1 with either antibody (0/12 and 0/10 patients; low staining in 2/12 with HPA021367), high/medium staining for IGF2BP2 with both antibodies (8/8 and 10/11 patients) and high/medium staining for IGF2BP3 in 2/12 patients. IGF2BP2 is thus the only family member with consistently detectable (high/medium) protein in gastric cancer; we report this as a descriptive parallel to the ACRG IGF2BP2 survival signal and not as mechanistic corroboration.

---

## 4. Discussion

The principal finding of this audit is that none of the IGF2BP family's prognostic expectations survived contact with a locked model: the primary median-split family was null, the single continuous signal that passed its family at the boundary dissolved on transfer to three non-overlapping cohorts, and the one external association that did pass BH belonged to a different family member in a same-institution cohort. What the audit exposed instead is more instructive than any of the individual tests: when we decomposed the boundary signal, it turned out to be a sample-composition effect — the estimate was already null on the Lauren-labeled subset before any adjustment (HR 1.11) and was carried by the 135 patients without Lauren labels, most of them from one tissue source site. An apparent prognostic signal, in other words, could be traced to which patients happened to carry a covariate label, not to tumor biology. We consider this the most transferable result of the audit: it shows what a locked-model design can do for a negative field — not rescue a weak signal, but explain precisely why it appeared.

This result speaks directly to the mechanism literature summarized in Table 1. Seven of the eight IGF2BP1 mechanism studies report pro-oncogenic effects — aerobic-glycolysis and immune-escape programs, PD-L1 stabilization, ferroptosis resistance [6–12] — and one reports tumor suppression through MYC degradation [13]. At the mRNA level, this audit offers no prognostic support for either reading. The only TCGA signal compatible with the pro-oncogenic prediction did not survive transfer to any external cohort, and its confinement to the unlabeled subgroup removes the last ground on which it could be read as biological. We therefore see no mRNA-level evidence for the pro-oncogenic prediction, and none for the anti-oncogenic reading either. Whether IGF2BP1 protein, which was not detectable by IHC in gastric cancer [26], behaves differently cannot be addressed here.

IGF2BP2 presents the opposite configuration, and it deserves separate treatment. Its six mechanism studies are uniformly pro-oncogenic [4,27–31], and the only BH-passing external association in this audit involved exactly that gene (ACRG, HR 1.34 per SD) — partial, direction-consistent support for the pro-oncogenic prediction. That support is, however, bounded. It is cross-cohort-unstable (TCGA HR 0.91, GSE15459 HR 0.88), absent from the primary median-split family, and anchored in a same-institution cohort, so it cannot ground a clinical claim. IGF2BP3 completes the gradient: eight uniformly pro-oncogenic mechanism studies [5,32–38] meet only nominal signals (ACRG q = 0.088; GSE15459 q = 0.246; TCGA q = 0.928) — echoing the guarded conclusion of the IMP3 prognostic meta-analysis [28] — the clearest example in this family of mechanism consistency without survival evidence. The enrichment analyses add a transcript-level echo of the same asymmetry: proliferation sets line up behind the IGF2BP2 signal (G2M, E2F and MYC targets, all FDR > 0.05) and interferon programs sit at the IGF2BP1-low end, but no set passes FDR < 0.05 in any comparison. Taken together, the direction of the strongest survival signal in this audit agrees with the dominant direction of the mechanism literature, but its fragility across cohorts is exactly what the mechanism studies cannot see.

A methodological lesson runs alongside, and it generalizes beyond this family. Median dichotomization replaces a measured distribution with a two-group contrast, discards information and can create residual confounding [39]; continuous modeling retains the distribution but is sensitive to which covariates share the model. In this family the two representations disagreed openly — the median-split arm was null while the continuous arm produced the boundary signal — and the disagreement was resolved not by choosing a winner but by decomposition. We traced the boundary estimate to the patients who lacked a Lauren label, and within that subgroup to a single tissue source site; no covariate adjustment reproduced the effect, because the effect was the sample. We would encourage audits of comparable claims to build this decomposition step into their design rather than to discover it after the fact. The within-family correlations add a caution of their own: because IGF2BP1/2/3 covary strongly (ρ 0.21–0.45 in every dataset), single-gene estimates are sensitive to whether the correlated family members are included, as the ACRG IGF2BP1 reversal (1.06 single-gene versus 0.86 joint) illustrates. The transcript-level facts that did replicate — tumor-versus-adjacent up-regulation of all three genes and the within-family covariation — are compatible with shared regulation of the family in gastric cancer [2] and constitute neither support nor refutation of a prognostic role. This parallels the lung-cancer audit, where IGF2BP2/3–SOX2 covariation was likewise the replicable transcript-level fact [14]; in gastric cancer the SOX2 correlation appears in only two of the four datasets, and the remaining partner-gene signals do not replicate. The m6A-reader biology of the family — transcript stabilization and translational control [2] — makes these correlations mechanistically plausible, but plausibility is exactly what correlation cannot supply. Where a prognostic role, if any, will be established is at the protein level: the appropriate next step is RIP/CLIP-style target validation and quantitative IHC scored in the same patients whose survival is being modeled. These are proposed experiments, not completed results.

This audit remains limited by what mRNA-level associations under one model form per prespecified family can say: there are no functional experiments, protein-level mechanisms are out of reach, smoking could not be controlled (field absent in all sources), Lauren entered only as an interaction test because coverage was 63.4%, and the GSE62254 measurement scale is unresolved (handled by rank-invariant methods). The ACRG cohort shares its institution with GSE84437; the identity audit found no patient-level overlap, but residual institutional effects cannot be excluded.

---

## 5. Conclusions

In this preregistered audit, no IGF2BP median-split marker associated with overall survival in TCGA-STAD under the primary model. The single continuous signal that passed its family at the boundary (IGF2BP1, q = 0.049) was not replicated in three non-overlapping cohorts, and decomposition showed it to be a sample-composition effect within TCGA. The only BH-passing external association involved a different family member (IGF2BP2 in ACRG, q = 0.040) and was not observed in TCGA or GSE15459. What replicated was the tumor-versus-adjacent up-regulation of all three genes and the within-family covariation — not a survival association. Mechanism-derived prognostic claims for this family in gastric cancer should be re-examined under prespecified, single-model designs before being used clinically.

---

## Table 1. Ledger of IGF2BP-family claims in gastric cancer (PubMed 2015–2026).

| Category | n | Direction-bearing studies | Representative claims (ref. no.) |
|---|---|---|---|
| IGF2BP1 mechanism studies with directional claim | **8** | **7 pro-oncogenic / 1 anti-oncogenic** (contradictory pair) | anti-oncogenic: Cancer Sci 2024 [13]; pro-oncogenic: [6–12] |
| IGF2BP2 mechanism studies with directional claim | **6** | pro-oncogenic (uniform) | [4,27–31] |
| IGF2BP3 mechanism studies with directional claim | **8** | pro-oncogenic (uniform) | e.g., "H19-PEG10/IGF2BP3 axis promotes gastric cancer progression" (PMID 29088808) [5]; "IGF2BP3 … potential oncogene … target of miR-34a" (PMID 28399871) [32]; all rows [5,32–38] |
| IGF2BP3 IHC/clinicopathological | see S1 | expression-outcome descriptive | [40] |
| IGF2BP3 meta-analysis | 1 | prognostic meta | [41] |
| m6A/other-context papers mentioning the family | see S1 | — | [42–44] (full ledger in Table S1) |
| **Total ledger** | **60** | **22 directional mechanism claims: IGF2BP1 7 pro/1 anti, IGF2BP2 6 pro, IGF2BP3 8 pro** | full per-study ledger in Table S1 |

*Source: PubMed search and classification (2026-12-03; search strings and raw API returns in the public repository). Counting rule: mechanism studies (cell/animal/molecular-axis) that experimentally implicate the family member in a directional role, including upstream-axis studies — applied consistently across family members. Among the eight IGF2BP1 mechanism studies carrying an explicit directional claim, 7 are pro-oncogenic and 1 anti-oncogenic; the IGF2BP2 (n = 6) and IGF2BP3 (n = 8) mechanism claims are uniformly pro-oncogenic. Not counted: one IGF2BP2 polymorphism–outcome study (PMID 26115082 [45], not a mechanism experiment) and one direction-ambiguous paper (PMID 38448411 [46], NFAT1/IRF1 anti-tumor context, annotated context). The full 60-row ledger with per-study direction is Table S1.*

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
- **Figure 3.** External nine-test forest plot: HR per SD with 95% CI per cohort/gene (joint continuous specification); single-gene sensitivity overlay.
- **Figure 4.** Co-expression heatmap: 10-variable panel, four datasets, Pearson primary (Spearman in Table S13); within-family correlations highlighted.
- **Figure 5.** GSEA NES heatmap: 50 Hallmark sets × three comparisons (sign-normalized; FDR annotated for FDR < 0.25; no set passes FDR < 0.05 in any comparison; full numeric results in Table S12).

## Supplementary materials

S1 full 60-paper claims ledger; S2 cohort accounting; S3 multiple-testing family map; S4 patient-identity audit (full distributions); S5 KM/log-rank (OS + PFI); S6 full coefficient tables; S7 RCS curves and statistics; S8 Lauren interaction; S9 GSE62254 scale note (verbatim depositor statement + discrepancy); S10 single-gene external sensitivity; S11 zero-OS sensitivity; S12 GSEA 150 rows; S13 co-expression 45 pairs × 4 datasets (Pearson + Spearman); S14 HPA per antibody; S15 patient-identity audit detail; S16 32-pair direction; S17 external KM descriptive curves; S18 IGF2BP distribution sanity checks; S19 software/version manifest; S20 expanded model (+Lauren +site); S21 Lauren-label/tissue-source-site decomposition of the boundary signal (post-review descriptive); S22 internal codenames and their manuscript terms.

---

## References

1. Cancer Genome Atlas Research Network. Comprehensive molecular characterization of gastric adenocarcinoma. *Nature* **2014**, *513*, 202–209. https://doi.org/10.1038/nature13480
2. Liu, S.; Ma, Z.; Ji, B.; Zhu, J. RNA-binding proteins as epithelial transcriptome orchestrators in gastric cancer: Immune-metabolic crosstalk and therapeutic vulnerability. *Int. J. Mol. Med.* **2026**, *57*. https://doi.org/10.3892/ijmm.2026.5827 (Review; article number to be completed from PubMed at submission)
3. Pádua, D.; Mesquita, P.; Almeida, R. The Epitranscriptomic Landscape of Gastric Cancer Stem Cells: The Emerging Role of m(6)A RNA Modifications. *Cancers* **2025**, *17*. https://doi.org/10.3390/cancers17213589 (Review)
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
20. Yang, H.-K.; Kim, H.; Kim, W.H.; Kim, Y.-W.; Kook, M.-C.; Park, Y.-K.; Kim, H.-H.; Lee, H.S.; Lee, K.H.; Gu, M.J.; et al. Predictive test for chemotherapy response in resectable gastric cancer: A multi-cohort, retrospective analysis. *Lancet Oncol.* **2018**, *19*, 629–638. https://doi.org/10.1016/S1470-2045(18)30108-6
21. Cristescu, R.; Lee, J.; Nebozhyn, M.; Kim, K.M.; Ting, J.C.; Wong, S.S.; Huang, J.; Yue, Y.G.; Wang, J.; Yu, K.; et al. Molecular analysis of gastric cancer identifies subtypes associated with distinct clinical outcomes. *Nat. Med.* **2015**, *21*, 449–456. https://doi.org/10.1038/nm.3850
22. Ooi, C.H.; Ivanova, T.; Wu, J.; Lee, M.; Tan, I.B.; Gopalakrishnan, V.; Hristidis, A.; Tan, S.H.; So, J.B.J.; Cheong, D.Y.; et al. Oncogenic pathway combinations predict clinical prognosis in gastric cancer. *PLoS Genet.* **2009**, *5*, e1000676. https://doi.org/10.1371/journal.pgen.1000676
23. Fang, Z.; Liu, X.; Peltzer, G.; Parikh, K.; Kancherla, J.; Mammarella, C.L.; Zhang, Y.; Billada, B.R.; Liu, Y.; Mazzola, S.A.; et al. GSEApy: A comprehensive package for performing gene set enrichment analysis in Python. *Bioinformatics* **2023**, *39*, btac757. https://doi.org/10.1093/bioinformatics/btac757
24. Subramanian, A.; Tamayo, P.; Mootha, V.K.; Mukherjee, S.; Ebert, B.L.; Gillette, M.A.; Paulovich, A.; Pomeroy, S.L.; Golub, T.R.; Lander, E.S.; et al. Gene set enrichment analysis: A knowledge-based approach for interpreting genome-wide expression profiles. *Proc. Natl. Acad. Sci. USA* **2005**, *102*, 15545–15550. https://doi.org/10.1073/pnas.0506580102
25. Liberzon, A.; Birger, C.; Thorvaldsdóttir, H.; Ghandi, M.; Mesirov, J.P.; Tamayo, P. The Molecular Signatures Database (MSigDB) hallmark gene set collection. *Cell Syst.* **2015**, *1*, 417–425. https://doi.org/10.1016/j.cels.2015.12.004
26. Uhlén, M.; Fagerberg, L.; Hallström, B.M.; Lindskog, C.; Oksvold, P.; Wallin, A.; Sivertsson, Å.; Kampf, C.; Sjöstedt, E.; Asplund, A.; et al. Tissue-based map of the human proteome. *Science* **2015**, *347*, 1260419. https://doi.org/10.1126/science.1260419
27. Royston, P.; Altman, D.G.; Sauerbrei, W. Dichotomizing continuous predictors in multiple regression: A bad idea. *Stat. Med.* **2006**, *25*, 127–141. https://doi.org/10.1002/sim.2331
28. Chen, L.; Xie, Y.; Li, X.; Gu, L.; Gao, Y.; Tang, L.; Chen, J.; Zhang, X. Prognostic value of high IMP3 expression in solid tumors: A meta-analysis. *Onco. Targets Ther.* **2017**, *10*, 2849–2863. https://doi.org/10.2147/OTT.S128810
29. Lee, D.; Yu, E.J.; Ham, I.H.; Hur, H. Clinicopathological Implication of Insulin-like Growth Factor-II mRNA-Binding Protein 3 (IMP3) Expression in Gastric Cancer. *Anticancer Res.* **2017**, *37*, 135–142.
30. Ge, L.; Rui, Y.; Wang, C.; Wu, Y.; Wang, H.; Wang, J. The RNA m(6)A reader IGF2BP3 regulates NFAT1/IRF1 axis-mediated anti-tumor activity in gastric cancer. *Cell Death Dis.* **2024**, *15*, 192. https://doi.org/10.1038/s41419-024-06566-0
31. Liang, Y.; Zhang, C.; Dai, D. Identification of DNA methylation-regulated differentially-expressed genes and related pathways using Illumina 450K BeadChip and bioinformatic analysis in gastric cancer. *Pathol. Res. Pract.* **2019**, *215*, 152570. https://doi.org/10.1016/j.prp.2019.152570
32. Tsuruta, S.; Ohishi, Y.; Fujiwara, M.; Ihara, E.; Ogawa, Y.; Oki, E.; Nakamura, M.; Oda, Y. Gastric hepatoid adenocarcinomas are a genetically heterogenous group; Most tumors show chromosomal instability, but MSI tumors do exist. *Hum. Pathol.* **2019**, *88*, 27–38. https://doi.org/10.1016/j.humpath.2019.03.006
33. Xiao, J.; Lin, L.; Luo, D.; Shi, L.; Chen, W.; Fan, H.; Li, Z.; Ma, X.; Ni, P.; Yang, L.; et al. Long noncoding RNA TRPM2-AS acts as a microRNA sponge of miR-612 to promote gastric cancer progression and radioresistance. *Oncogenesis* **2020**, *9*, 29. https://doi.org/10.1038/s41389-020-0215-2
34. Liu, X.; Chen, Z.; Zhao, X.; Huang, M.; Wang, C.; Peng, W.; Yin, J.; Li, J.; He, G.; Li, X.; et al. Effects of IGF2BP2, KCNQ1 and GCKR polymorphisms on clinical outcome in metastatic gastric cancer treated with EOF regimen. *Pharmacogenomics* **2015**, *16*, 959–970. https://doi.org/10.2217/pgs.15.49
35. Liu, D.; Xia, A.D.; Wu, L.P.; Li, S.; Zhang, K.; Chen, D. IGF2BP2 promotes gastric cancer progression by regulating the IGF1R-RhoA-ROCK signaling pathway. *Cell. Signal.* **2022**, *94*, 110313. https://doi.org/10.1016/j.cellsig.2022.110313
36. Li, Y.; Wang, Z.; Gao, P.; Cao, D.; Dong, R.; Zhu, M.; Fei, Y.; Zuo, X.; Cai, J. CircRHBDD1 promotes immune escape via IGF2BP2/PD-L1 signaling and acts as a nanotherapeutic target in gastric cancer. *J. Transl. Med.* **2024**, *22*, 704. https://doi.org/10.1186/s12967-024-05498-9
37. Zhang, Q.; Liu, X.; Chen, Y.; Wang, R.; Zhao, S.; Tian, Y.; Li, S.; Liu, X. IGF2BP2 regulates gastric cancer radiotherapy resistance through HIF1α-mediated glycolysis. *Front. Oncol.* **2025**, *15*, 1512177. https://doi.org/10.3389/fonc.2025.1512177
38. Cai, X.; Li, X.; Zhang, M.; Dong, Z.; Weng, Y.; Yu, W. RBM15 promotes lipogenesis and malignancy in gastric cancer by regulating N6-Methyladenosine modification of ACLY mRNA in an IGF2BP2-dependent manner. *Biochim. Biophys. Acta Mol. Cell Biol. Lipids* **2025**, *1870*, 159580. https://doi.org/10.1016/j.bbalip.2024.159580
39. Du, J.; Li, L.; Chen, B.; Chen, Y.; Wang, Q.; Ma, J. Transcriptional and post-transcriptional convergence of HES1 and IGF2BP2 sustains CSF2-dependent metabolic adaptability in gastric Cancer. *Cell. Signal.* **2026**, *138*, 112234. https://doi.org/10.1016/j.cellsig.2025.112234
40. Zhou, Y.; Huang, T.; Siu, H.L.; Wong, C.C.; Dong, Y.; Wu, F.; Zhang, B.; Wu, W.K.; Cheng, A.S.; Yu, J.; et al. IGF2BP3 functions as a potential oncogene and is a crucial target of miR-34a in gastric carcinogenesis. *Mol. Cancer* **2017**, *16*, 77. https://doi.org/10.1186/s12943-017-0647-2
41. Zhang, J.; Ding, F.; Jiao, D.; Li, Q.; Ma, H. The Aberrant Expression of MicroRNA-125a-5p/IGF2BP3 Axis in Advanced Gastric Cancer and Its Clinical Relevance. *Technol. Cancer Res. Treat.* **2020**, *19*, 1533033820917332. https://doi.org/10.1177/1533033820917332
42. Lin, K.; Lin, X.; Luo, F. IGF2BP3 boosts lactate generation to accelerate gastric cancer immune evasion. *Apoptosis* **2024**, *29*, 2147–2160. https://doi.org/10.1007/s10495-024-02020-w
43. Ma, J.; Wang, L.; Liu, T.; Yang, R.; Chen, Y. ARPC1B promotes gastric cancer tumorigenesis via IGF2BP3-mediated stabilization of HK2 mRNA and glycolytic reprogramming. *Eur. J. Med. Res.* **2026**, online ahead of print. https://doi.org/10.1186/s40001-026-04087-4
44. Yang, Y.; Ye, H.; Qin, S.; Lin, M.; Liu, Y.; Li, X. M6A reader IGF2BP3 stabili1zes SLC7A11 to antagonize ferroptosis and promote gastric tumorigenesis. *Cell. Signal.* **2026**, *139*, 112295. https://doi.org/10.1016/j.cellsig.2025.112295
45. Yu, T.; Ran, L.; Zhao, H.; Yin, P.; Li, W.; Lin, J.; Mao, H.; Cai, D.; Ma, Q.; Pan, X.; et al. Circular RNA circ-TNPO3 suppresses metastasis of GC by acting as a protein decoy for IGF2BP3 to regulate the expression of MYC and SNAIL. *Mol. Ther. Nucleic Acids* **2021**, *26*, 649–664. https://doi.org/10.1016/j.omtn.2021.08.029
46. Zhu, X.; Chen, H.; Xu, K.; Liu, Y.; Li, H.; Sang, Y.; Zhao, Y.; Liu, X.; Wang, X.; Cui, X.; et al. RBM15 Enhances 5-Fluorouracil Drug Sensitivity and Suppresses Gastric Cancer Progression by Modulating N6-Methyladenosine Modification of ECT2-Dependent IGF2BP3. *Research* **2026**, *9*, 1108. https://doi.org/10.34133/research.1108


---

## [To be completed before submission]

- Author list, contributions, funding, data availability (repository + OSF), AI-assistance statement per MDPI policy
- Cover letter: preregistration (OSF x8rn3), negative-result framing, journal-fit paragraph
