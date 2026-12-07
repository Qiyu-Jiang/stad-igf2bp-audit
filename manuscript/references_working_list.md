# References — working list for manuscript draft v0.2

## Cohorts and data sources
1. Cancer Genome Atlas Research Network. Comprehensive molecular characterization of gastric adenocarcinoma. **Nature** 2014;513:202–209. (PMID 25079317) — TCGA-STAD; Lauren labels via cBioPortal `stad_tcga_pub`.
2. Cristescu R, et al. Molecular analysis of gastric cancer identifies subtypes, hallmarks of EMT and sensitivity to targeted therapy. **Nat Med** 2015;21:449–456. (PMID 26121728) — GSE62254/ACRG.
3. GSE84437 — GEO SuperSeries "Molecular subtypes in gastric cancer" (Yonsei cohort, Illumina HumanHT-12 v3, GPL6947; 433 unique patients). GEO-linked PubMed IDs: 29567071 (Yang HK, et al. Predictive test for chemotherapy response in resectable gastric cancer: a multi-cohort, retrospective analysis. **Lancet Oncol** 2018;19(5):629–638) and 32293340 (BMC Cancer 2020, cell-line MRI study); 29567071 serves as the cohort description reference.
4. GSE15459 — GEO series "Gastric Cancer Project '08 (Singapore Patient Cohort)" (Affymetrix U133Plus2, GPL570; 192 patients after depositor exclusions). Cohort citation: Ooi CH, et al. Oncogenic pathway combinations predict clinical prognosis in gastric cancer. **PLoS Genet** 2009;5:e1000676. (PMID 19798449).
5. UCSC Xena. Goldman MJ, et al. Visualizing and interpreting cancer genomics data via the Xena platform. **Nat Biotechnol** 2020;38:675–678. (PMID 32228209) — `TCGA.STAD.sampleMap/HiSeqV2`, MD5-verified download.
6. Cerami E, et al. The cBio Cancer Genomics Portal. **Cancer Discov** 2012;2:401–404. (PMID 22588877) — Lauren classification source.
7. Human Protein Atlas, version 26.0. Uhlen M, et al. Tissue-based map of the human proteome. **Science** 2015;347:1260419. (PMID 25613900) — per-antibody IHC counts.

## Methods and template
8. Template robustness audit: **Genes** 2026;17:1540 (IGF2BP family × LUAD/LUSC survival audit). — design template for this audit.
9. Benjamini Y, Hochberg Y. Controlling the false discovery rate. **J R Stat Soc B** 1995;57:289–300.
10. Harrell FE, et al. Multivariable prognostic models (restricted cubic splines). **Stat Med** 1996;15:361–387.
11. Davidson-Pilon C. lifelines: survival analysis in Python. **J Open Source Softw** 2019;4:1317. (version 0.30.3)
12. Subramanian A, et al. Gene Set Enrichment Analysis. **Proc Natl Acad Sci USA** 2005;102:15545–15550. (PMID 16199517) — Hallmark v2024.1 (Liberzon A, et al. **Cell Syst** 2015;1:417–425).
13. Fang Z, Liu X, Geltink R, et al. GSEAPY: gene set enrichment analysis in Python. **Bioinformatics** 2023;39:btac757. (gseapy 1.3.2; phenotype-label-order normalization described in Methods 2.7)

## IGF2BP-family gastric-cancer claims (Table 1 / S1; per-study PMIDs in the 60-row ledger)
14. The eight IGF2BP1 direction-bearing mechanism studies (7 pro / 1 anti): PMIDs 38115228 (Cancer Sci 2024, anti-oncogenic), 35489385, 38029830, 37817028, 40188301, 42881250, 42725716, 41782876 (pro-oncogenic). IGF2BP2 (6 mechanism-directional, all pro): 36358799, 35306138, 39080693, 40469197, 39549859, 41213416. IGF2BP3 (8 mechanism-directional, all pro): 29088808, 28399871, 32266868, 39397122, 41803983, 41352745, 34703650, 41635511. Not counted: one IGF2BP2 polymorphism–outcome study (26115082, not a mechanism experiment); one direction-ambiguous paper (38448411, context).
15. PMID 28652767 — IMP3 prognostic meta-analysis (Onco Targets Ther 2017).
16. PMID 28011483 — IMP3 clinicopathological study (Anticancer Res 2017).
17. Remaining ledger citations — auto-generated from `claim_papers_STAD_分类表.csv` (60 rows) in the SI build pass.

*[Placeholder numbering; final numbered reference list to be compiled at submission; every item to be re-verified against PubMed. GSE84437/GSE15459 GEO-linked PMIDs confirmed via eutils esummary 2026-12-07.]*

## Notes
- GSE84437 `[III]` sub-series handling (50 samples without survival fields) and GSE15459 `[EXCLUDED]` handling (8 samples) are documented in Supplementary Note S2 (cohort accounting).
- The GSE84433 positive control for the identity audit shares platform and patients with GSE84437 (same series family).
