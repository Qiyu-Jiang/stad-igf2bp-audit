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

# ---------------- Figure 1: cohort assembly and audit flow (v0.6 redraw) ----------------
W, H = 171.0, 196.0
fig, ax = plt.subplots(figsize=(W / 25.4, H / 25.4))
ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
C_MAIN, C_GREY, C_TXT, C_LBL = "#2a6fdb", "#6e7781", "#1f2328", "#57606a"

NODES, BOXES, EDGES, TEXTS = [], [], [], []
WARN = []

def box(nid, x, y, w, h, text, kind="pre", fs=6.4, bold=False, lsp=1.20):
    if kind == "src":
        fc, ec, ls, lw = "#f6f8fa", C_GREY, "-", 0.9
    elif kind == "cohort":
        fc, ec, ls, lw = "#eef3fb", C_MAIN, "-", 0.9
    elif kind == "pre":
        fc, ec, ls, lw = "#eef3fb", C_MAIN, "-", 1.0
    elif kind == "post":
        fc, ec, ls, lw = "#ffffff", "#57606a", (0, (3.0, 1.8)), 1.0
    patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.30",
                           fc=fc, ec=ec, lw=lw, ls=ls)
    ax.add_patch(patch)
    t = ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs,
                color=C_TXT, fontweight="bold" if bold else "normal", linespacing=lsp)
    fig.canvas.draw(); ren = fig.canvas.get_renderer(); inv = ax.transData.inverted()
    while fs > 5.5:
        bb = t.get_window_extent(ren)
        (x0, y0) = inv.transform((bb.x0, bb.y0)); (x1, y1) = inv.transform((bb.x1, bb.y1))
        tw, th = abs(x1 - x0), abs(y1 - y0)
        if tw <= w - 1.6 and th <= h - 1.1:
            break
        fs = round(fs - 0.1, 1); t.set_fontsize(fs)
    if fs < 5.9:
        WARN.append("font %.1f %s (tw=%.1f / w=%.1f)" % (fs, nid, tw, w))
    NODES.append((nid, x, y, w, h, kind, fs)); BOXES.append((nid, patch))
    TEXTS.append((nid + "|" + text[:28].replace("\n", " "), t))
    return nid

def edge(src, dst, pts, color=None, lw=0.85, ms=7.5):
    if color is None:
        color = C_GREY if dict((n[0], n[5]) for n in NODES)[dst] == "post" else C_MAIN
    pts = [tuple(p) for p in pts]
    if len(pts) > 2:
        ax.plot([p[0] for p in pts[:-1]], [p[1] for p in pts[:-1]], color=color, lw=lw,
                solid_capstyle="butt", solid_joinstyle="miter", zorder=1)
    ax.add_patch(FancyArrowPatch(pts[-2], pts[-1], arrowstyle="-|>", mutation_scale=ms,
                                 lw=lw, color=color, shrinkA=0, shrinkB=0, zorder=2))
    EDGES.append({"src": src, "dst": dst, "pts": pts})

def label(txt, y, fs=7.4):
    ax.text(0.6, y, txt, ha="left", va="center", fontsize=fs, fontweight="bold",
            color=C_LBL, linespacing=1.15)

label("Data\nsources", 185.0)
label("Cohort\nassembly", 148.0)
label("Prespecified\nanalyses", 105.0)
label("Post hoc /\ndescriptive", 32.0)

# ---------------- Band A ----------------
box("S_expr", 14, 178, 26, 14, "TCGA expression\nXena HiSeqV2\n450 columns", "src", fs=6.2)
box("S_clin", 42, 178, 34, 14, "TCGA clinical\nGDC manifest + CDR\nICD-O-3 site 369/369", "src", fs=6.2)
box("S_laur", 78, 178, 26, 14, "Lauren labels\ncBioPortal\n284/412 labelled", "src", fs=6.1)
box("S_geo", 106, 178, 64, 14, "GEO external series\nGSE84437 · GSE84433\nGSE62254 · GSE15459", "src", fs=6.1)

# ---------------- Band B ----------------
box("F450", 14, 146, 17, 14, "450 columns", "cohort", fs=6.4)
box("F415", 33, 146, 25, 14, "415 primary\n(−01)", "cohort", fs=6.3)
box("F411", 60, 146, 22, 14, "∩ GDC manifest\n411 patients", "cohort", fs=6.2)
box("F369", 84, 146, 28, 14, "Complete covariates\n369 patients\n146 OS · 124 PFI", "cohort", fs=6.0, bold=True)
box("N35", 14, 126, 20, 12, "35 adjacent\nnormal (−11)", "cohort", fs=6.2)
box("N32", 36, 126, 18, 12, "32 matched\npairs", "cohort", fs=6.3)
box("E1", 120, 146, 16, 14, "GSE84437\n433 pts\n209 events", "cohort", fs=6.0)
box("E3", 139, 146, 16, 14, "GSE62254\nACRG\n300 / 148", "cohort", fs=6.0)
box("E4", 156, 146, 14, 14, "GSE15459\n192 / 95", "cohort", fs=6.0)
box("G33", 124, 126, 17.5, 12, "GSE84433 [II]\nsub-series", "cohort", fs=6.0)

# ---------------- Band C ----------------
box("C1", 14, 92, 44, 30,
    "TCGA prespecified families (n = 369)\n"
    "• Primary: joint median split (3)\n"
    "• Single-gene median split (3)\n"
    "• Continuous per SD (3)\n"
    "• KM / log-rank: OS, PFI (6)\n"
    "• RCS: non-linearity + overall (6)\n"
    "• GSEA: TCGA only, 3 × 50 sets",
    "pre", fs=6.2)
box("C4", 66, 94, 34, 28,
    "Co-expression\n(prespecified family, ix)\n10-var panel · 45 pairs\n4 datasets\nPearson · Spearman\nBH per dataset (45)",
    "pre", fs=6.1)
box("C3", 116, 94, 52, 28,
    "External nine-test family (prespecified)\n"
    "joint 3-gene continuous model\n3 cohorts × 3 genes · per-cohort z\n"
    "BH within 9 tests",
    "pre", fs=6.1)
box("C5", 14, 64, 44, 22, "Lauren interaction (n = 215)\nintestinal or diffuse\n3 single + 1 joint tests", "pre", fs=6.1)
box("C6", 66, 64, 34, 22, "Expanded model\n+ Lauren + site (n = 234)\npost-primary, prespecified", "pre", fs=6.0)

# ---------------- Band D ----------------
box("D4", 14, 38, 44, 18, "Boundary-signal decomposition\n(S21, post hoc)\nLauren-label · TCGA-VQ site", "post", fs=6.1)
box("D5", 14, 10, 44, 18, "Tumour–adjacent direction\n32 matched pairs · all three up", "post", fs=6.1)
box("DS", 66, 42, 34, 14, "Sensitivity analyses\n(post hoc) S10 single-gene\n• S11 zero-OS · 3 cohorts", "post", fs=5.9)
box("D1", 66, 18, 34, 18, "Identity audit (descriptive)\nGSE84437×GSE84433 r 0.99\nGSE84437×ACRG r ≤ 0.64", "post", fs=5.9)
box("D6", 116, 40, 52, 18, "HPA IHC (descriptive)\nper-antibody staining · v26.0", "post", fs=6.1)
box("S_hpa", 116, 14, 28, 14, "HPA v26.0\n(data source)", "src", fs=6.1)

# ---------------- Edges ----------------
edge("S_expr", "F450", [(26, 178), (26, 160)])
edge("F450", "F415", [(31, 153), (33, 153)])
edge("F415", "F411", [(58, 153), (60, 153)])
edge("F411", "F369", [(82, 153), (84, 153)])
edge("S_clin", "F411", [(68, 178), (68, 160)])
edge("F450", "N35", [(20, 146), (20, 138)])
edge("N35", "N32", [(34, 132), (36, 132)])
edge("S_geo", "E1", [(128, 178), (128, 160)])
edge("S_geo", "E3", [(147, 178), (147, 160)])
edge("S_geo", "E4", [(163, 178), (163, 160)])
# 369 / Lauren
edge("F369", "C1", [(88, 146), (88, 144.6), (35, 144.6), (35, 122)])
edge("F369", "C4", [(96, 146), (96, 122)])
edge("F369", "C5", [(86, 146), (86, 142.8), (60.8, 142.8), (60.8, 90), (44, 90), (44, 86)])
edge("S_laur", "C5", [(104, 178), (104, 163), (116, 163), (116, 124), (63.6, 124), (63.6, 88), (40, 88), (40, 86)])
edge("F369", "D4", [(90, 146), (90, 141.0), (62.2, 141.0), (62.2, 46), (58, 46)])
edge("F369", "C6", [(94, 146), (94, 139.8), (65.0, 139.8), (65.0, 90), (70, 90), (70, 86)])  # site covariate (ICD-O-3)
_t_site = ax.text(72.0, 88.6, "site", fontsize=6.0, color="#1f2328", ha="left", va="center")
TEXTS.append(("site label", _t_site))
edge("C5", "C6", [(58, 75), (66, 75)])
edge("N32", "D5", [(45, 126), (45, 124), (59.4, 124), (59.4, 31), (38, 31), (38, 28)])
# external -> prespecified
edge("E1", "C3", [(121, 146), (121, 122)])
edge("E3", "C3", [(147, 146), (147, 122)])
edge("E4", "C3", [(163, 146), (163, 122)])
edge("E1", "C4", [(120, 157), (114.2, 157), (114.2, 116), (100, 116)])
edge("E3", "C4", [(144.5, 146), (144.5, 144.5), (112.6, 144.5), (112.6, 110), (100, 110)])
edge("E4", "C4", [(160, 146), (160, 143.3), (111.0, 143.3), (111.0, 104), (100, 104)])
# external -> post hoc
edge("E3", "DS", [(142, 146), (142, 142.1), (107.8, 142.1), (107.8, 44), (100, 44)])
edge("E1", "D1", [(124, 146), (124, 140.9), (104.6, 140.9), (104.6, 38.6), (84, 38.6), (84, 36)])
edge("E3", "D1", [(150, 146), (150, 139.7), (103.0, 139.7), (103.0, 40.0), (78, 40.0), (78, 36)])
edge("G33", "D1", [(124, 132), (101.4, 132), (101.4, 37.2), (72, 37.2), (72, 36)])
# HPA
edge("S_hpa", "D6", [(130, 28), (130, 40)])

# ---------------- legend ----------------
ax.text(14, 3.6,
        "Solid box = prespecified analysis family; dashed box = post hoc or descriptive analysis; "
        "blue arrow = prespecified input; grey arrow = post hoc or descriptive input.",
        ha="left", va="center", fontsize=6.3, style="italic", color=C_LBL)
ax.text(14, 0.6,
        "Note: ever-smoking covariate unobtainable in all sources; removed by dated plan amendment (Section 2.11).",
        ha="left", va="center", fontsize=6.3, style="italic", color=C_LBL)


fig._f1_edges = EDGES; fig._f1_nodes = dict((n[0], n[1:]) for n in NODES)
fig._f1_boxes = BOXES; fig._f1_texts = TEXTS
fig.savefig(os.path.join(FIG, 'Figure1.png'), dpi=400, bbox_inches='tight')
from PIL import Image as _PIL1
import tifffile as _tiff1
_im1 = _PIL1.open(os.path.join(FIG, 'Figure1.png')).convert('RGB')
_tiff1.imwrite(os.path.join(FIG, 'Figure1.tif'), np.asarray(_im1), photometric='rgb', compression='zlib', resolution=(300, 300))
print('Figure1 saved', os.path.getsize(os.path.join(FIG,'Figure1.png'))//1024, 'KB png,', os.path.getsize(os.path.join(FIG,'Figure1.tif'))//1024, 'KB tif')
from PIL import Image as _PILImage
_w = _PILImage.open(os.path.join(FIG, 'Figure1.png')).size[0]
assert _w >= 2021, f'Figure1 width {_w}px < 2021px (17.1cm @300dpi)'
print('Figure1 width OK:', _w, 'px =', round(_w/6.732), 'dpi @17.1cm')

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
    ax.set_title(f"{g} — {ep}", fontsize=9)
    if (g, ep) == ("IGF2BP1", "OS"): ax.text(-0.13, 1.12, "(a)", transform=ax.transAxes, fontsize=11, fontweight="bold")
    if (g, ep) == ("IGF2BP1", "PFI"): ax.text(-0.13, 1.12, "(b)", transform=ax.transAxes, fontsize=11, fontweight="bold")
    ax.text(0.98, 0.97, note, ha="right", va="top", transform=ax.transAxes, fontsize=7.5,
            bbox=dict(fc="white", ec="#d0d7de", lw=0.6, pad=2.5))
    ax.set_ylim(0, 1.02); ax.set_xlabel("Time (days)" if ep == "OS" else "Time to progression (days)")
    ax.set_ylabel("Survival probability"); ax.legend(fontsize=7, frameon=False, loc="lower left")
fig.tight_layout()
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
                    va="center", fontsize=8.2, family="Arial")
            ytick.append(y); ylab.append(f"{g} · {'joint' if spec == 'joint' else 'single-gene'}")
    ax.axvline(1, color="#888", lw=0.8, ls="--")
    ax.set_yticks(ytick); ax.set_yticklabels(ylab, fontsize=8.5)
    ax.invert_yaxis(); ax.set_xscale("log"); ax.set_xlim(0.6, 2.35)
    ax.set_ylim(0.3, -2.75)
    ax.set_title(labels[c], fontsize=8.5, fontweight="bold", loc="left", pad=3)
axes[2].set_xticks([0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 2.0])
axes[2].set_xticklabels(["0.6", "0.8", "1.0", "1.2", "1.4", "1.6", "2.0"])
axes[2].set_xlabel("Hazard ratio per SD (log scale; 95% CI)")
fig.text(0.01, 0.005, "Filled squares = joint three-gene model (primary, prespecified) · hollow circles = single-gene sensitivity (model-form dependence)",
         fontsize=8.0, style="italic")
fig.tight_layout(rect=(0, 0.035, 1, 1.0))
save(fig, "Figure3")

# ---------------- Figure 4: co-expression heatmaps (2x2 panels; r = Pearson) ----------------
co = pd.read_csv(os.path.join(REPO, "d4_results", "coexpression_4datasets.tsv"), sep="\t")
VARS = ["IGF2BP1", "IGF2BP2", "IGF2BP3", "MYC", "ERBB2", "FGFR2", "CDKN2A", "SOX2", "TP53", "age"]
dsorder = ["TCGA_369", "GSE84437", "GSE62254", "GSE15459"]  # 与 tsv dataset 列一致
fig, axes = plt.subplots(2, 2, figsize=(7.6, 7.2), gridspec_kw={"wspace": 0.16, "hspace": 0.28})
for k, (ax, ds) in enumerate(zip(axes.ravel(), dsorder)):
    sub = co[co.dataset == ds]
    assert len(sub) == 45, (ds, len(sub))
    M = pd.DataFrame(np.nan, index=VARS, columns=VARS)
    for _, r in sub.iterrows():
        M.loc[r.var1, r.var2] = M.loc[r.var2, r.var1] = r.rho_pearson
    for v in VARS:
        M.loc[v, v] = np.nan  # 对角线不画（非配对）
    fam_cells = [M.loc["IGF2BP1","IGF2BP2"], M.loc["IGF2BP1","IGF2BP3"], M.loc["IGF2BP2","IGF2BP3"]]
    assert not any(pd.isna(x) for x in fam_cells), (ds, fam_cells)
    Mv = np.ma.masked_invalid(M.values.astype(float))
    im = ax.imshow(Mv, cmap="RdBu_r", vmin=-0.6, vmax=0.6)
    row, col = divmod(k, 2)
    ax.set_xticks(range(10)); ax.set_xticklabels(VARS if row == 1 else [], rotation=90, fontsize=8)
    ax.set_yticks(range(10)); ax.set_yticklabels(VARS if col == 0 else [], fontsize=8)
    fam_idx = [(0,1), (0,2), (1,2)]
    for (i, j) in fam_idx:
        ax.add_patch(Rectangle((j-0.5, i-0.5), 1, 1, fill=False, ec="#1a7f37", lw=1.6))
        ax.add_patch(Rectangle((i-0.5, j-0.5), 1, 1, fill=False, ec="#1a7f37", lw=1.6))
    # second replicated pattern: IGF2BP3-CDKN2A (IGF2BP3 idx 2, CDKN2A idx 6) - orange
    for (i, j) in [(2, 6)]:
        ax.add_patch(Rectangle((j-0.5, i-0.5), 1, 1, fill=False, ec="#d97706", lw=1.6))
        ax.add_patch(Rectangle((i-0.5, j-0.5), 1, 1, fill=False, ec="#d97706", lw=1.6))
    ax.set_title({"TCGA_369": "TCGA (n=369)", "GSE84437": "GSE84437 (n=433)",
                  "GSE62254": "ACRG (n=300)", "GSE15459": "GSE15459 (n=192)"}[ds], fontsize=9.5)
    ax.tick_params(length=0)
    for sp in ax.spines.values(): sp.set_visible(False)
cbar = fig.colorbar(im, ax=axes, fraction=0.03, pad=0.02)
cbar.set_label("Pearson r", fontsize=8.5)
save(fig, "Figure4")

# ---------------- Figure 5: GSEA NES heatmap (transposed: 3 comparisons x 50 sets; all 150 results) ----------------
g = pd.read_csv(os.path.join(REPO, "d5_results", "gsea_hallmark_tcga_150.tsv"), sep="\t")
comps = ["IGF2BP1_high_vs_low", "IGF2BP2_high_vs_low", "IGF2BP3_high_vs_low"]
piv = g.pivot_table(index="Term", columns="comparison", values="NES")
fdr = g.pivot_table(index="Term", columns="comparison", values="FDR q-val")
piv = piv.reindex(piv.mean(axis=1).sort_values().index)  # 列按平均 NES 排序
pivT, fdrT = piv.T, fdr.T  # 3 x 50
fig, ax = plt.subplots(figsize=(7.2, 3.6))
im = ax.imshow(pivT.values.astype(float), cmap="RdBu_r", vmin=-2, vmax=2, aspect="auto")
ax.set_yticks(range(3)); ax.set_yticklabels(["IGF2BP1", "IGF2BP2", "IGF2BP3"], fontsize=9.5)
ax.set_xticks(range(len(pivT.columns)))
ax.set_xticklabels([t.replace("HALLMARK_", "") for t in pivT.columns], rotation=90, fontsize=7.5)
for i, comp in enumerate(comps):
    for j, term in enumerate(pivT.columns):
        f = fdrT.loc[comp, term]
        if f < 0.25:
            ax.text(j, i, "%.2f" % f, ha="center", va="center", fontsize=5.6,
                    color="white" if abs(pivT.values[i, j]) > 1.2 else "#1f2328", rotation=90)
ax.tick_params(length=0)
for sp in ax.spines.values(): sp.set_visible(False)
cbar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
cbar.set_label("Normalized NES (positive = high group)", fontsize=8)
fig.tight_layout()
save(fig, "Figure5")
print("ALL FIGURES DONE ->", FIG)
