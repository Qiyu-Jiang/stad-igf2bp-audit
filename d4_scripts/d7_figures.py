# -*- coding: utf-8 -*-
"""STAD x IGF2BP audit -- publication figures 1-5 from frozen result files.
No new analyses: all inputs are the committed result TSVs; KM curves are
deterministic re-derivations of the locked cohort file (log-rank p asserted
against the frozen km_logrank_results.tsv values).
Output: manuscript/figures/Figure{1..5}.{png,tif} @300dpi, Arial."""
import os, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test

plt.rcParams.update({"font.family": "Arial", "font.size": 8.5, "axes.linewidth": 0.8,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "ps.fonttype": 42})

REPO = r"C:\Users\Administrator\Desktop\stad-igf2bp-audit"
SRC = r"C:\Users\Administrator\stad_audit_data"
FIG = os.path.join(REPO, "manuscript", "figures")
os.makedirs(FIG, exist_ok=True)
GENES = ["IGF2BP1", "IGF2BP2", "IGF2BP3"]
CUT = {"IGF2BP1": 3.4479, "IGF2BP2": 10.0841, "IGF2BP3": 8.0925}

def save(fig, name, dpi=300):
    fig.savefig(os.path.join(FIG, name + ".png"), dpi=dpi, bbox_inches="tight")
    png = os.path.join(FIG, name + ".png")
    import numpy as np, tifffile
    from PIL import Image
    im = Image.open(png).convert("RGB")
    tifffile.imwrite(os.path.join(FIG, name + ".tif"), np.asarray(im),
                     photometric="rgb", compression="zlib", resolution=(300, 300))
    print(name, "saved", os.path.getsize(png) // 1024, "KB png,", os.path.getsize(os.path.join(FIG, name + ".tif")) // 1024, "KB tif")

# ---------------- Figure 1: cohort assembly flow ----------------
fig, ax = plt.subplots(figsize=(7.2, 4.6))
ax.axis("off")
def box(x, y, w, h, text, fc="#eef3fb", ec="#2a6fdb", fs=8, bold=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.015",
                                fc=fc, ec=ec, lw=1.0))
    ax.text(x + w/2, y + h/2, text, ha="center", va="center", fontsize=fs,
            fontweight="bold" if bold else "normal", wrap=True)
def arrow(x1, y1, x2, y2, style="-|>", ls="-", color="#2a6fdb"):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle=style,
                                 mutation_scale=10, lw=1.0, color=color, linestyle=ls))
ax.set_xlim(0, 1); ax.set_ylim(0, 1)
ax.text(0.5, 0.965, "Cohort assembly and audit flow", ha="center", fontsize=11, fontweight="bold")
# TCGA chain
box(0.02, 0.80, 0.22, 0.10, "UCSC Xena HiSeqV2\n450 columns\n(md5-verified)", bold=True)
box(0.28, 0.80, 0.22, 0.10, "Primary tumors -01\n415 samples")
box(0.54, 0.80, 0.22, 0.10, "∩ GDC manifest\n411 patients")
box(0.80, 0.80, 0.18, 0.10, "Complete covariates\n369 (146 OS events)", fc="#ddf4ff", bold=True)
arrow(0.24, 0.85, 0.28, 0.85); arrow(0.50, 0.85, 0.54, 0.85); arrow(0.76, 0.85, 0.80, 0.85)
# Branch B
box(0.02, 0.60, 0.30, 0.12, "Lauren labels (cBioPortal)\n284/412 labeled; 234/369 = 63.4%\n→ Branch B (interaction only)", fc="#fff8c5", fs=7.5)
box(0.36, 0.62, 0.30, 0.10, "Smoking covariate: empty in all\n3 sources → v1.2.1 amendment\n(dated, commit e5b48d6)", fc="#fff8c5")
box(0.70, 0.62, 0.28, 0.10, "32 matched -01/-11 pairs\n(tumor vs adjacent direction)", fc="#f6f8fa")
arrow(0.13, 0.80, 0.13, 0.72); arrow(0.62, 0.80, 0.55, 0.72)
# External
box(0.02, 0.42, 0.33, 0.10, "GSE84437 (Yonsei, HT-12 v3)\n483 → 433 patients, 209 events", fc="#f6f8fa", fs=7)
box(0.36, 0.42, 0.30, 0.10, "GSE62254 / ACRG (U133Plus2)\n300 patients, 148 events", fc="#f6f8fa")
box(0.70, 0.42, 0.28, 0.10, "GSE15459 (U133Plus2)\n200 → 192 patients, 95 events", fc="#f6f8fa")
ax.text(0.5, 0.555, "External re-estimation arm (9-test family, M3 joint three-gene models)", ha="center", fontsize=8.5, style="italic")
arrow(0.35, 0.57, 0.17, 0.52); arrow(0.51, 0.57, 0.51, 0.52); arrow(0.65, 0.57, 0.84, 0.52)
# Identity audit
box(0.19, 0.26, 0.62, 0.10, "Expression-profile identity audit: GSE84437 × ACRG\npositive control (GSE84433) best-match r median 0.99; cross-platform max 0.64\n→ same institution, non-overlapping patients, different platform", fc="#ddf4ff")
arrow(0.51, 0.42, 0.51, 0.36)
# Analyses
box(0.02, 0.03, 0.25, 0.16, "Main arm + expanded\nM2/M1/M3/KM/RCS/Lauren\nExpanded model, n=234", fs=7)
box(0.28, 0.08, 0.22, 0.10, "Co-expression\n45 pairs × 4 datasets\nPearson + Spearman", )
box(0.54, 0.08, 0.22, 0.10, "GSEA (TCGA)\n3 contrasts × 50 Hallmark\nsign-normalized")
box(0.80, 0.08, 0.18, 0.10, "HPA IHC v26.0\nper-antibody counts")
arrow(0.17, 0.26, 0.13, 0.18); arrow(0.45, 0.26, 0.39, 0.18); arrow(0.60, 0.26, 0.65, 0.18); arrow(0.74, 0.26, 0.89, 0.18)
save(fig, "Figure1", dpi=400)

# ---------------- Figure 2: KM curves ----------------
co = pd.read_csv(os.path.join(SRC, "d1", "tcga_analysis_cohort_lauren.tsv"), sep="\t")
assert len(co) == 369 and co.OS_event.sum() == 146
km_ref = pd.read_csv(os.path.join(REPO, "d2_results", "km_logrank_results.tsv"), sep="\t")
fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.8))
panels = [("IGF2BP1", "OS", axes[0,0]), ("IGF2BP2", "OS", axes[0,1]),
          ("IGF2BP3", "OS", axes[1,0]), ("IGF2BP1", "PFI", axes[1,1])]
for g, ep, ax in panels:
    tcol, ecol = (f"{ep}_time_days", f"{ep}_event")
    hi = co[co[f"{g}_expr"] > CUT[g]]; lo = co[co[f"{g}_expr"] <= CUT[g]]  # 冻结口径：严格大于中位
    kmf_h, kmf_l = KaplanMeierFitter(), KaplanMeierFitter()
    kmf_h.fit(hi[tcol], hi[ecol], label=f"high (n={len(hi)}, ev={int(hi[ecol].sum())})")
    kmf_l.fit(lo[tcol], lo[ecol], label=f"low (n={len(lo)}, ev={int(lo[ecol].sum())})")
    kmf_h.plot_survival_function(ax=ax, color="#c22222", lw=1.4, ci_show=False)
    kmf_l.plot_survival_function(ax=ax, color="#2a6fdb", lw=1.4, ci_show=False)
    row = km_ref[(km_ref.gene == g) & (km_ref.endpoint == ep)]
    assert len(row) == 1 and abs(row.cutoff.iloc[0] - CUT[g]) < 1e-4
    lr = logrank_test(hi[tcol], lo[tcol], hi[ecol], lo[ecol])
    assert abs(lr.p_value - row.p.iloc[0]) < 1e-4, (g, ep, lr.p_value, row.p.iloc[0])
    note = "log-rank p = %.4g (q = %.3g)" % (row.p.iloc[0], row.q.iloc[0])
    if row.q.iloc[0] < 0.05: note += " *"
    ax.set_title(f"{g} — {ep}   (median split at {CUT[g]})", fontsize=9)
    ax.text(0.98, 0.97, note, ha="right", va="top", transform=ax.transAxes, fontsize=7.5,
            bbox=dict(fc="white", ec="#d0d7de", lw=0.6, pad=2.5))
    ax.set_ylim(0, 1.02); ax.set_xlabel("Time (days)" if ep == "OS" else "Time to progression (days)")
    ax.set_ylabel("Survival probability"); ax.legend(fontsize=7, frameon=False, loc="lower left")
fig.suptitle("TCGA-STAD median-split Kaplan–Meier curves, unadjusted (OS: prespecified family; PFI: descriptive, not model-adjusted)", fontsize=10, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.96))
save(fig, "Figure2")

# ---------------- Figure 3: external forest plot (one subplot per cohort) ----------------
ext = pd.read_csv(os.path.join(REPO, "d3_results", "external_cox_9test.tsv"), sep="\t")
sg = pd.read_csv(os.path.join(REPO, "d3_results", "external_single_gene_sensitivity.tsv"), sep="\t")
cohorts = ["GSE84437", "GSE62254", "GSE15459"]
labels = {"GSE84437": "GSE84437 (n=433, 209 events)", "GSE62254": "GSE62254 / ACRG (n=300, 148 events)",
          "GSE15459": "GSE15459 (n=192, 95 events)"}
fig, axes = plt.subplots(3, 1, figsize=(7.4, 6.6), sharex=True,
                         gridspec_kw={"hspace": 0.42})
yrows = {"joint": 0, "single": -0.42}
for ax, c in zip(axes, cohorts):
    ytick, ylab = [], []
    for gi, g in enumerate(GENES):
        y0 = -gi
        for spec, marker, alpha in [("joint", "s", 1.0), ("single", "o", 0.55)]:
            src = ext if spec == "joint" else sg
            r = src[(src.cohort == c) & (src.gene == g)].iloc[0]
            y = y0 + yrows[spec]
            star = "  ** BH q=0.040" if (spec == "joint" and c == "GSE62254" and g == "IGF2BP2") else ""
            ax.plot([r.CI_low, r.CI_high], [y, y], color="#1f2328", lw=1.0)
            ax.plot(r.HR_per_SD, y, marker, color="#c22222" if (spec == "joint" and r.q_BH_9test < 0.05) else "#2a6fdb",
                    ms=5, alpha=alpha, zorder=3)
            ax.text(r.CI_high + 0.02, y, "HR %.2f (%.2f–%.2f) p=%.3g%s" % (r.HR_per_SD, r.CI_low, r.CI_high, r.p, star),
                    va="center", fontsize=6.6, family="Arial")
            ytick.append(y); ylab.append(f"{g} · {'joint M3' if spec == 'joint' else 'single-gene'}")
    ax.axvline(1, color="#888", lw=0.8, ls="--")
    ax.set_yticks(ytick); ax.set_yticklabels(ylab, fontsize=7.5)
    ax.invert_yaxis(); ax.set_xscale("log"); ax.set_xlim(0.6, 2.35)
    ax.set_ylim(0.3, -2.75)
    ax.set_title(labels[c], fontsize=8.5, fontweight="bold", loc="left", pad=3)
axes[2].set_xticks([0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 2.0])
axes[2].set_xticklabels(["0.6", "0.8", "1.0", "1.2", "1.4", "1.6", "2.0"])
axes[2].set_xlabel("Hazard ratio per SD (log scale; 95% CI)")
fig.suptitle("External re-estimation: IGF2BP per-SD effect on OS\n(joint three-gene model = prespecified primary; one of nine tests passes BH: ACRG IGF2BP2 q = 0.040)",
             fontsize=9.5, y=0.985)
fig.text(0.01, 0.005, "Filled squares = joint M3 (primary, prespecified) · hollow circles = single-gene sensitivity (model-form dependence)",
         fontsize=6.8, style="italic")
fig.tight_layout(rect=(0, 0.02, 1, 0.90))
save(fig, "Figure3")

# ---------------- Figure 4: co-expression heatmaps ----------------
co = pd.read_csv(os.path.join(REPO, "d4_results", "coexpression_4datasets.tsv"), sep="\t")
VARS = ["IGF2BP1", "IGF2BP2", "IGF2BP3", "MYC", "ERBB2", "FGFR2", "CDKN2A", "SOX2", "TP53", "age"]
dsorder = ["TCGA_369", "GSE84437", "GSE62254", "GSE15459"]  # 与 tsv dataset 列一致
fig, axes = plt.subplots(1, 4, figsize=(10.5, 3.1), gridspec_kw={"wspace": 0.42})
for ax, ds in zip(axes, dsorder):
    sub = co[co.dataset == ds]
    assert len(sub) == 45, (ds, len(sub))
    M = pd.DataFrame(np.nan, index=VARS, columns=VARS)
    for _, r in sub.iterrows():
        M.loc[r.var1, r.var2] = M.loc[r.var2, r.var1] = r.rho_pearson
    for i, v in enumerate(VARS):
        M.loc[v, v] = np.nan  # 对角线不画（非配对）
    fam_cells = [M.loc["IGF2BP1","IGF2BP2"], M.loc["IGF2BP1","IGF2BP3"], M.loc["IGF2BP2","IGF2BP3"]]
    assert not any(pd.isna(x) for x in fam_cells), (ds, fam_cells)
    Mv = np.ma.masked_invalid(M.values.astype(float))
    im = ax.imshow(Mv, cmap="RdBu_r", vmin=-0.6, vmax=0.6)
    ax.set_xticks(range(10)); ax.set_xticklabels(VARS, rotation=90, fontsize=6)
    ax.set_yticks(range(10)); ax.set_yticklabels(VARS if ds == dsorder[0] else [], fontsize=6)
    fam_idx = [(0,1), (0,2), (1,2)]
    for (i, j) in fam_idx:
        ax.add_patch(Rectangle((j-0.5, i-0.5), 1, 1, fill=False, ec="#1a7f37", lw=1.6))
        ax.add_patch(Rectangle((i-0.5, j-0.5), 1, 1, fill=False, ec="#1a7f37", lw=1.6))
    ax.set_title({"TCGA_369": "TCGA (n=369)", "GSE84437": "GSE84437 (n=433)",
                  "GSE62254": "ACRG (n=300)", "GSE15459": "GSE15459 (n=192)"}[ds], fontsize=9)
    ax.tick_params(length=0)
    for s in ax.spines.values(): s.set_visible(False)
cbar = fig.colorbar(im, ax=axes, fraction=0.018, pad=0.015)
cbar.set_label("Pearson ρ", fontsize=8)
fig.suptitle("Co-expression panel (10 variables, 45 pairs per dataset; green boxes = within-family correlations, significant in all four datasets under both methods; BH per dataset)",
             fontsize=8.5, y=1.04)
save(fig, "Figure4")

# ---------------- Figure 5: GSEA NES heatmap (50 sets x 3 comparisons; all 150 results) ----------------
g = pd.read_csv(os.path.join(REPO, "d5_results", "gsea_hallmark_tcga_150.tsv"), sep="\t")
comps = ["IGF2BP1_high_vs_low", "IGF2BP2_high_vs_low", "IGF2BP3_high_vs_low"]
piv = g.pivot_table(index="Term", columns="comparison", values="NES")
fdr = g.pivot_table(index="Term", columns="comparison", values="FDR q-val")
piv = piv.reindex(piv.mean(axis=1).sort_values().index)  # 行按平均 NES 排序
fig, ax = plt.subplots(figsize=(7.2, 9.0))
im = ax.imshow(piv.values.astype(float), cmap="RdBu_r", vmin=-2, vmax=2, aspect="auto")
ax.set_xticks(range(3))
ax.set_xticklabels([c.replace("_high_vs_low", "") for c in comps], fontsize=9)
ax.xaxis.set_ticks_position("top")
ax.set_yticks(range(len(piv)))
ax.set_yticklabels([t.replace("HALLMARK_", "") for t in piv.index], fontsize=6)
for i, term in enumerate(piv.index):
    for j, comp in enumerate(comps):
        f = fdr.loc[term, comp]
        if f < 0.25:
            ax.text(j, i, "%.2f" % f, ha="center", va="center", fontsize=5.5,
                    color="white" if abs(piv.values[i, j]) > 1.2 else "#1f2328")
ax.tick_params(length=0)
for s in ax.spines.values(): s.set_visible(False)
cbar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
cbar.set_label("Normalized NES (positive = high group)", fontsize=8)
fig.suptitle("GSEA against 50 Hallmark sets, TCGA median splits (sign-normalized; FDR within comparison;\nFDR values annotated for FDR < 0.25; no set passes FDR < 0.05 in any comparison; all 150 rows in Table S12)",
             fontsize=9, y=0.995)
save(fig, "Figure5")
print("ALL FIGURES DONE ->", FIG)
