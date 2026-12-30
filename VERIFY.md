# VERIFY — one-command reproduction of the headline numbers

Repository: https://github.com/Qiyu-Jiang/stad-igf2bp-audit  ·  package: v0.6 (2026-12-30)

Every number in the manuscript body is traced to a committed result file by `verify_numbers.py`; the entries below give a single command per headline number (run from the repository root, Python 3.12 with pandas/numpy/scipy/lifelines/matplotlib; versions in Supplementary Table S19). `verify/show_value.py` reads the committed TSV/JSON result files under `d1_results/` … `d5_results/` and `hpa/`; no network access or raw data download is required.

## Gates (exit code 0 = PASS)

| Gate | Command |
|---|---|
| Numeric traceability: every numeric token in the manuscript body resolves to a committed result file | `python verify/verify_numbers.py` |
| Citation-number semantics (20 assertions) | `python verify/verify_citation_semantics.py` |
| Quantitative summary sentences (S13/S10/S11, Table 1 sums) recomputable from the tables | `python verify/verify_summary_claims.py` |
| Figure 1 geometry and connection semantics (25 boxes, 29 arrows; required link list of the redraw spec) | `python verify/fig1_qc.py` |

## Headline numbers

| Headline value in the text | One-command reproduction |
|---|---|
| Cohort chain 450 → 415 → 411 → 369 | `python verify/show_value.py d1_results/tcga_queue_accounting.txt --cat` |
| Analysis cohort n = 369, OS events = 146 | `python verify/show_value.py d2_results/cox_ladder_results.tsv --where family=M2_primary,gene=IGF2BP1 --field n,events` |
| PFI events = 124 | `python verify/show_value.py d1_results/tcga_analysis_cohort.tsv --sum PFI_event` |
| Lauren coverage 234/369 = 63.4% | `python verify/show_value.py manuscript/SI_tables.md --grep 63.4%` |
| Primary family (joint median split): HR, 95% CI, p, BH q | `python verify/show_value.py d2_results/cox_ladder_results.tsv --where family=M2_primary --field gene,HR,CI_low,CI_high,p,q` |
| Single-gene median split (M1 family) | `python verify/show_value.py d2_results/cox_ladder_results.tsv --where family=M1_single --field gene,HR,CI_low,CI_high,p,q` |
| Continuous per SD, joint (M3 family) | `python verify/show_value.py d2_results/cox_ladder_results.tsv --where family=M3_continuous --field gene,HR,CI_low,CI_high,p,q` |
| KM/log-rank OS (IGF2BP1) | `python verify/show_value.py d2_results/km_logrank_results.tsv --where gene=IGF2BP1,endpoint=OS --field p,q` |
| KM/log-rank PFI (IGF2BP1; q = 0.018) | `python verify/show_value.py d2_results/km_logrank_results.tsv --where gene=IGF2BP1,endpoint=PFI --field p,q` |
| RCS overall association (IGF2BP1) and non-linearity | `python verify/show_value.py d2_results/rcs_results.tsv --where gene=IGF2BP1 --field family,stat,df,p,q` |
| Lauren interaction, per-gene tests | `python verify/show_value.py d2_results/lauren_interaction_results.tsv --field gene,stat_lr,df,p,q,n,events` |
| Lauren interaction, joint 3-df test (LR and P) | `python verify/show_value.py d2_results/lauren_interaction_joint.json --key joint_LR_3df` |
| Expanded model (+Lauren +site), median-split joint (n = 234, 83 events) | `python verify/show_value.py d2_results/expanded_model_results.tsv --where family=M2e_median_joint --field gene,HR,CI_low,CI_high,q_BH3,n,events` |
| Boundary-signal decomposition: labeled / +Lauren / +Lauren +site | `python verify/show_value.py d2_results/expanded_model_decomposition.tsv --where n=234 --field set,HR,CI_low,CI_high,p` |
| Boundary-signal decomposition: unlabeled (n = 135) and VQ-excluded (n = 309) | `python verify/show_value.py d2_results/expanded_model_decomposition.tsv --where events=63 --field set,n,HR,CI_low,CI_high,p` |
| External nine-test family: per-cohort n and events | `python verify/show_value.py d3_results/external_cox_9test.tsv --where gene=IGF2BP1 --field cohort,n,events` |
| External nine-test family: all nine HR per SD, 95% CI, p, BH q | `python verify/show_value.py d3_results/external_cox_9test.tsv --field cohort,gene,HR_per_SD,CI_low,CI_high,p,q_BH_9test` |
| Single-gene external sensitivity (S10), e.g. ACRG IGF2BP1 | `python verify/show_value.py d3_results/external_single_gene_sensitivity.tsv --where cohort=GSE62254,gene=IGF2BP1 --field HR_per_SD` |
| Zero-OS sensitivity (S11), e.g. GSE84437 IGF2BP1 (n = 431, 2 deaths removed) | `python verify/show_value.py d3_results/external_zero_os_sensitivity.tsv --where cohort=GSE84437,gene=IGF2BP1 --field n,zero_os_excluded,HR_per_SD` |
| Identity audit: GSE84437×GSE84433 positive-control median best-match r | `python verify/show_value.py d2_results/identity_audit.json --key positive_control.median_best` |
| Identity audit: GSE84437×ACRG cross-platform max r | `python verify/show_value.py d2_results/identity_audit.json --key cross_all.max` |
| Identity audit: clinical-consistent max r and pairs beyond 99.9th percentile | `python verify/show_value.py d2_results/identity_audit.json --key clinical_consistent.max` |
| Identity audit: count of clinical-consistent pairs beyond the 99.9th percentile | `python verify/show_value.py d2_results/identity_audit.json --key clinical_consistent.n_exceed_p999` |
| Tumour–adjacent direction, 32 pairs: up/down counts, median log2 difference, Wilcoxon p | `python verify/show_value.py d2_results/tcga_32pair_direction.json --field gene,n_up,n_down,median_diff,wilcoxon_p` |
| Co-expression: IGF2BP3–CDKN2A in TCGA (Pearson r and q; Spearman rho and q) | `python verify/show_value.py d4_results/coexpression_4datasets.tsv --where dataset=TCGA_369,var1=IGF2BP3,var2=CDKN2A --field rho_pearson,q_BH_45,rho_spearman,q_spearman_BH45` |
| Co-expression: within-family pairs in TCGA (Pearson q / Spearman q) | `python verify/show_value.py d4_results/coexpression_4datasets.tsv --where dataset=TCGA_369,var1=IGF2BP1 --field var2,rho_pearson,q_BH_45,q_spearman_BH45` |
| GSEA: IGF2BP2 G2M_CHECKPOINT NES and FDR | `python verify/show_value.py d5_results/gsea_hallmark_tcga_150.tsv --where comparison=IGF2BP2_high_vs_low,Term=HALLMARK_G2M_CHECKPOINT --field NES,FDR_q-val` |
| GSEA: IGF2BP1 interferon-alpha / gamma NES and FDR | `python verify/show_value.py d5_results/gsea_hallmark_tcga_150.tsv --where comparison=IGF2BP1_high_vs_low --field Term,NES,FDR_q-val --rows 2` |
| HPA IHC per antibody (high, medium, n patients) | `python verify/show_value.py hpa/hpa_stomach_cancer_ihc.tsv --field gene,antibody,high,medium,n_patients` |
| Claims ledger counts (59 rows; 23 directional mechanism claims) | `python verify/verify_summary_claims.py` |

## Implementation note

- `verify_numbers.py` indexes 43 committed result files (d1–d5, hpa) and 7,969 distinct numeric values; if an archived raw-data directory is present (`STAD_RAW_DATA`, or `../stad_audit_data` next to the repository) its tables are added to the index, but the gate passes without it.
- `verify_summary_claims.py` re-derives every quantitative summary sentence from `manuscript/SI_tables.md` and the `d3_results/` TSVs, and checks that the Table 1 n-column sums to 59 (8+6+9+2+1+1+1+2+29).
- `fig1_qc.py` re-renders Figure 1 from `d4_scripts/d7_figures.py`, then checks box overlaps, text margins (>=0.9 mm), arrow–box and arrow–text collisions, and the connection semantics: every link starts at a source or cohort box and ends at an analysis box (the only analysis→analysis link is Lauren interaction → expanded model), and the 29 links include the 9-connection list of the redraw specification.
- All figure files in `manuscript/figures/` are regenerated deterministically by `d4_scripts/d7_figures.py`; the submission .docx files are built by `d4_scripts/d10_build_docx.py` and `d4_scripts/d11_build_si_docx.py`.

