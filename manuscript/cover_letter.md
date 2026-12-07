# Cover Letter — Genes (MDPI), Bioinformatics section

Dear Editor,

We are pleased to submit our manuscript entitled **"Robustness Audit of IGF2BP1/2/3–Overall Survival Associations in Gastric Adenocarcinoma: A Preregistered Reanalysis Across Representation Forms and Three Non-Overlapping Cohorts"** for consideration in *Genes* (Bioinformatics section).

**Fit with the journal.** This manuscript follows the audit design recently published in your journal — the preregistered IGF2BP family robustness audit in lung adenocarcinoma and lung squamous cell carcinoma (Genes 2026;17:1540) — and applies the same locked-model methodology to gastric adenocarcinoma, where the IGF2BP family carries an unresolved directional contradiction in the mechanism literature (seven pro-oncogenic versus one anti-oncogenic IGF2BP1 mechanism studies; Table 1). A second audit-style study in the same series (Genes 2026;17:111459) further establishes the journal's interest in this format. Our work extends the genre to a family whose gastric-cancer prognostic claims have never been tested under a single prespecified model.

**What we did.** Under an analysis plan frozen in a public repository before model fitting (https://github.com/Qiyu-Jiang/stad-igf2bp-audit) and registered with a third-party timestamp at OSF (https://osf.io/x8rn3), we tested the IGF2BP1/2/3 tumor-mRNA association with overall survival in TCGA-STAD (369 patients, 146 deaths) under median-split (primary), continuous and restricted-cubic-spline representations, and re-estimated all nine gene effects in three non-overlapping gastric-cancer cohorts (GSE84437 n=433, GSE62254/ACRG n=300, GSE15459 n=192) under the prespecified joint three-gene specification. Co-expression (45 pairs × 4 datasets), gene set enrichment (150 tests), protein-level correlates (Human Protein Atlas) and an expression-profile patient-identity audit complete the audit. Every headline number has a one-command reproduction entry in the repository.

**Principal findings.** The primary median-split family was null (all q ≥ 0.29). The single continuous signal that passed the prespecified family at the boundary (IGF2BP1, q = 0.049) was not replicated in any external cohort and — as a post-review decomposition showed — was confined to the TCGA patients without Lauren labels, a subgroup dominated by a single tissue source site. The only BH-passing external association involved a different family member (IGF2BP2 in ACRG, HR 1.34, q = 0.040) and was not observed in TCGA or GSE15459. What replicates across four cohorts and both correlation methods is the tumor-versus-adjacent upregulation of all three genes and the within-family covariation — not a survival association. We believe this negative-result framing, with its full audit trail, is precisely the kind of evidence that prevents mechanism-derived prognostic claims from hardening into clinical dogma, and it is presented in the audit format your journal has established.

**Ethics and data.** The study used only publicly available, de-identified data (TCGA, GEO, Human Protein Atlas); no new human subjects work was performed. The OSF registration is currently under a temporary embargo and will be released publicly on the day of submission, with the DOI quoted in the Data Availability Statement.

This manuscript is original, has not been published previously, and is not under consideration elsewhere. All authors have approved the submission. [AI-assistance disclosure per journal policy — see manuscript Section 2.11.]

We suggest the following reviewers (no conflicts of interest): [optional, to be completed by the authors].

Sincerely,

[Corresponding author name, affiliation, email, ORCID]

**Enclosures:** Manuscript (docx); Figures 1–5 (TIFF 300 dpi + PNG); Supplementary Materials S1–S21 (docx); preregistration link; public repository link.
