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

REPO = r"C:\Users\Administrator\Desktop\stad\stad-igf2bp-audit"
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

# ---------------- Figure 1: cohort assembly flow (label column + flow area) ----------------
fig, ax = plt.subplots(figsize=(7.2, 6.4))
ax.axis("off")
ax.set_xlim(0, 100); ax.set_ylim(0, 100)
C_MAIN, C_GREY, C_TXT, C_LBL = "#2a6fdb", "#8c959f", "#1f2328", "#57606a"
def box(x, y, w, h, text, fc="#eef3fb", ec=C_MAIN, fs=7.5, bold=False, lsp=1.25):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.35",
                                fc=fc, ec=ec, lw=0.9))
    ax.text(x + w/2, y + h/2, text, ha="center", va="center", fontsize=fs,
            color=C_TXT, fontweight="bold" if bold else "normal", linespacing=lsp)
def stage(text, y):
    ax.text(0.8, y, text, ha="left", va="center", fontsize=7.8, fontweight="bold",
            color=C_LBL, linespacing=1.2)
F1_ARROWS = []
def arrow(x1, y1, x2, y2, color=C_MAIN, head=True):
    F1_ARROWS.append((x1, y1, x2, y2))
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2),
                                 arrowstyle="-|>" if head else "-",
                                 mutation_scale=9, lw=1.0, color=color,
                                 shrinkA=0, shrinkB=0))
# ---- Row 1: data sources (flow area x>=11) ----
stage("Data\nsources", 97)
box(11.5, 93, 28, 8, "TCGA expression — Xena\nHiSeqV2: 450 columns",
    fc="#f6f8fa", ec=C_GREY, fs=7.5)
box(41, 93, 28, 8, "TCGA clinical — GDC + CDR\nOS / PFI, age, sex, stage, site",
    fc="#f6f8fa", ec=C_GREY)
box(70.5, 93, 28, 8, "Lauren labels — cBioPortal\n284/412 patients labeled",
    fc="#f6f8fa", ec=C_GREY)
# ---- Row 2: cohort assembly funnel ----
stage("Cohort\nassembly", 82.25)
box(11.5, 78, 19.5, 8.5, "Xena expression\n450 columns")
box(34, 78, 19.5, 8.5, "Primary tumors (-01)\n415 samples")
box(56.5, 78, 19.5, 8.5, "∩ GDC manifest\n411 patients")
box(79, 78, 19.5, 8.5, "Complete covariates\n369 patients\n(146 OS, 124 PFI)",
    fc="#ddf4ff", bold=True, fs=7.0)
# collector bus: sources -> rail -> first funnel box
arrow(25.5, 93, 25.5, 90.6)
arrow(55, 93, 55, 90.6)
arrow(84.5, 93, 84.5, 90.6)
arrow(21.25, 90.6, 21.25, 87.1)
ax.plot([21.25, 84.5], [90.6, 90.6], color=C_MAIN, lw=1.0, solid_capstyle="butt")
arrow(31.3, 82.25, 33.7, 82.25); arrow(53.8, 82.25, 56.2, 82.25); arrow(76.3, 82.25, 78.7, 82.25)
# ---- Row 3: analysis arms ----
stage("Analysis\narms", 48)
arrow(88.75, 78, 88.75, 70.6)
ax.plot([24, 88.75], [70.6, 70.6], color=C_MAIN, lw=1.0, solid_capstyle="butt")
arrow(24, 70.6, 24, 62.6)
arrow(76, 70.6, 76, 62.6)
box(11.5, 33, 43, 29,
    "TCGA analysis arm (n = 369)\n"
    "Primary family: 3 median-split genes, joint\n"
    "Single-gene median-split (3 tests)\n"
    "Continuous per-SD, genes held linear (3)\n"
    "KM / log-rank: OS and PFI\n"
    "Restricted cubic splines (shape checks)\n"
    "Lauren interaction family (coverage 63.4%):\n"
    "interaction only, no stratifying model\n"
    "Expanded model: + Lauren + site (n = 234)",
    fs=7.4)
box(57, 54.5, 41, 7.5, "External re-estimation arm — 9-test joint family\n(non-overlapping patients; per-cohort z-scores)",
    fs=7.3)
box(57, 43.5, 12.6, 8, "GSE84437\n433 pts\n209 events", fc="#f6f8fa", ec=C_GREY, fs=6.6)
box(71.2, 43.5, 12.6, 8, "ACRG (62254)\n300 pts\n148 events", fc="#f6f8fa", ec=C_GREY, fs=6.4)
box(85.4, 43.5, 12.6, 8, "GSE15459\n192 pts\n95 events", fc="#f6f8fa", ec=C_GREY, fs=6.6)
box(57, 33, 41, 8, "Identity audit: positive control r (median) 0.99;\ncross-platform max 0.64 → same institution,\nnon-overlapping patients, different platform",
    fc="#ddf4ff", fs=6.6)
arrow(63.3, 54.5, 63.3, 52.1)
arrow(77.5, 54.5, 77.5, 52.1)
arrow(91.7, 54.5, 91.7, 52.1)
arrow(77.5, 43.5, 77.5, 41.4)
# ---- Row 4: descriptive / context analyses ----
stage("Context\nanalyses", 15.5)
arrow(24, 33, 24, 24)
arrow(74, 33, 74, 24)
ax.plot([22, 88], [24, 24], color=C_MAIN, lw=1.0, solid_capstyle="butt")
box(11.5, 11, 21, 9, "Co-expression\n45 pairs × 4 datasets\nPearson + Spearman", fc="#ffffff", ec=C_GREY, fs=7)
box(33.5, 11, 21, 9, "GSEA (TCGA)\n3 × 50 Hallmark sets\nsign-normalized NES", fc="#ffffff", ec=C_GREY, fs=7)
box(55.5, 11, 21, 9, "Tumor–adjacent\n32 matched pairs\nall three up", fc="#ffffff", ec=C_GREY, fs=7)
box(77.5, 11, 21, 9, "HPA IHC (v26.0)\nper-antibody\nstaining counts", fc="#ffffff", ec=C_GREY, fs=7)
for xc in (22, 44, 66, 88):
    arrow(xc, 24, xc, 20.6)
ax.text(50, 4, "Note: ever-smoking covariate unobtainable in all sources; removed by dated plan amendment (Section 2.11).",
        ha="center", va="center", fontsize=7, style="italic", color=C_LBL)
fig._f1_arrows = F1_ARROWS
save(fig, "Figure1", dpi=400)
from PIL import Image as _PILImage
_w = _PILImage.open(os.path.join(FIG, "Figure1.png")).size[0]
assert _w >= 2021, f"Figure1 width {_w}px < 2021px (17.1cm @300dpi)"
print("Figure1 width OK:", _w, "px =", round(_w/6.732), "dpi @17.1cm")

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
