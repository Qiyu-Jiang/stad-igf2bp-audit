# D9: 共表达面板 — 9 变量 (IGF2BP1/2/3 + MYC + ERBB2/HER2 + FGFR2 + CDKN2A + SOX2 + TP53 + age) x 36 对
# 4 数据集 (TCGA 369 主臂 + 84437 433 + 62254 300 + 15459 192)；Spearman（跨平台尺度无关，秩不变）；
# BH 每数据集一族（36 检验）；TCGA 存储尺度声明；MYC 仅"转录本协变"声明
import os, json, gzip
import pandas as pd
import numpy as np
from scipy.stats import spearmanr

DATA = r"C:\Users\Administrator\stad_audit_data"
D1 = os.path.join(DATA, "d1")
D4 = os.path.join(DATA, "d4")
os.makedirs(D4, exist_ok=True)
GENES = ["IGF2BP1", "IGF2BP2", "IGF2BP3", "MYC", "ERBB2", "FGFR2", "CDKN2A", "SOX2", "TP53"]
PANEL = GENES + ["age"]
pairs = [(PANEL[i], PANEL[j]) for i in range(len(PANEL)) for j in range(i + 1, len(PANEL))]
print("pairs:", len(pairs))

def spearman_table(df, dataset):
    rows = []
    for a, b in pairs:
        d = df[[a, b]].dropna()
        rho, p = spearmanr(d[a], d[b])
        rows.append(dict(dataset=dataset, var1=a, var2=b, n=len(d), rho=float(rho), p=float(p)))
    return rows

def bh(pvals):
    n = len(pvals)
    order = np.argsort(pvals)
    ranked = np.asarray(pvals)[order]
    qs = ranked * n / (np.arange(n) + 1)
    qs = np.minimum.accumulate(qs[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(qs, 1.0)
    return out

all_rows = []

# ---------- TCGA（369 主臂，Xena 存储尺度声明） ----------
xn = pd.read_csv(os.path.join(DATA, "TCGA_STAD_HiSeqV2_xena.txt.txt"), sep="\t", index_col=0)
xn.columns = [c.strip() for c in xn.columns]
lauren = pd.read_csv(os.path.join(D1, "tcga_analysis_cohort_lauren.tsv"), sep="\t")
samples = [s for s in lauren["sample"] if s in set(xn.columns)]
print(f"TCGA matched: {len(samples)}")
sub = xn.loc[GENES, samples].T.astype(float)
sub["age"] = lauren.set_index("sample").loc[samples, "age"].values
tcga_df = sub
rows = spearman_table(tcga_df.reset_index(drop=True), "TCGA_369")
all_rows += rows

# ---------- GSE84437 (433, log2(x+1) 与 D6 一致；age 连续) ----------
titles, chars = [], []
with gzip.open(os.path.join(DATA, "GSE84437_series_matrix.txt.gz"), "rt", encoding="utf-8", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_title"):
            titles = [t.strip().strip('"') for t in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            chars.append([t.strip().strip('"') for t in line.rstrip("\n").split("\t")[1:]])
        elif line.startswith("!series_matrix_table_end"):
            break
meta = {}
for i, k in enumerate(titles):
    m = {}
    for row in chars:
        v = row[i] if i < len(row) else ""
        if v.startswith("age:"):
            m["age"] = float(v.split(":", 1)[1])
    meta[k] = m
expr = pd.read_csv(os.path.join(D1, "GSE84437_expr_genes.tsv"), sep="\t", index_col=0)
expr.columns = [c.strip() for c in expr.columns]
samples = [c for c in expr.columns if c in meta]
print(f"84437 matched: {len(samples)}")
sub = np.log2(expr.loc[GENES, samples].astype(float) + 1.0).T
sub["age"] = [meta[s].get("age", np.nan) for s in samples]
rows = spearman_table(sub.reset_index(drop=True), "GSE84437")
all_rows += rows

# ---------- GSE62254 (300, 存储尺度) ----------
clin = pd.read_csv(os.path.join(D1, "gse62254_clinical_os.tsv"), sep="\t")
expr = pd.read_csv(os.path.join(D1, "GSE62254_expr_genes.tsv"), sep="\t", index_col=0)
expr.columns = [c.strip() for c in expr.columns]
clin["title"] = clin["title"].str.strip()
samples = [c for c in expr.columns if c in set(clin["title"])]
print(f"62254 matched: {len(samples)}")
ci = clin.set_index("title")
sub = expr.loc[GENES, samples].astype(float).T
sub["age"] = [float(ci.loc[s, "age"]) for s in samples]
rows = spearman_table(sub.reset_index(drop=True), "GSE62254")
all_rows += rows

# ---------- GSE15459 (192, log2(x+1)) ----------
import xlrd
wb = xlrd.open_workbook(os.path.join(DATA, "GSE15459_outcome.xls"))
sh = wb.sheet_by_index(0)
out = {}
for r in range(1, sh.nrows):
    cel = str(sh.cell_value(r, 2)).strip().upper().replace(".CEL", "")
    if cel:
        out[cel] = float(sh.cell_value(r, 4))  # Age_at_surgery
expr = pd.read_csv(os.path.join(D1, "GSE15459_expr_genes.tsv"), sep="\t", index_col=0)
expr.columns = [c.strip() for c in expr.columns]
kept = [c for c in expr.columns if "[EXCLUDED]" not in c]
bases = [c.replace(" [EXCLUDED]", "").strip().upper() for c in kept]
samples = [(c, b) for c, b in zip(kept, bases) if b in out]
print(f"15459 matched: {len(samples)}")
expr_kept = expr[[c for c, b in samples]]
sub = np.log2(expr_kept.loc[GENES].astype(float) + 1.0).T
sub.index = [b for c, b in samples]
sub["age"] = [out[b] for c, b in samples]
rows = spearman_table(sub.reset_index(drop=True), "GSE15459")
all_rows += rows

# ---------- BH 每数据集一族 ----------
co = pd.DataFrame(all_rows)
co["q_BH_36"] = 0.0
for ds, gdf in co.groupby("dataset"):
    co.loc[gdf.index, "q_BH_36"] = bh(gdf["p"].values)
co.to_csv(os.path.join(D4, "coexpression_4datasets.tsv"), sep="\t", index=False)

sig = co[co.q_BH_36 < 0.05]
print(f"total rows: {len(co)} | q<0.05: {len(sig)}")
print(sig.to_string(index=False))
json.dump({"panel": PANEL, "pairs": len(pairs), "datasets": co["dataset"].unique().tolist(),
           "method": "Spearman rank correlation, complete cases per pair; BH within each dataset family (36 tests)",
           "tcga_scale_note": "Xena HiSeqV2 stored log2 scale used as-is (declared per frozen plan)",
           "myc_note": "transcript covariation only - no protein/mechanism claim",
           "n_sig_q05": len(sig),
           "sig_rows": sig.to_dict(orient="records")},
          open(os.path.join(D4, "coexpression_summary.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print("D9 DONE ->", D4)
