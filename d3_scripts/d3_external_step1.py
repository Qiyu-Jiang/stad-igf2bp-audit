# D6: 外部三队列分析就绪表（84437 / 62254-ACRG / 15459）
# 冻结规则: 每队列独立重估、各自标准化 per SD; 84437/15459 log2(x+1), 62254 不变换;
# 15459 按 [EXCLUDED] 表头剔除 8 例 -> 192; 不可估规则拟合前生效
import gzip, os, re, json
import pandas as pd
import numpy as np

DATA = r"C:\Users\Administrator\stad_audit_data"
D1 = os.path.join(DATA, "d1")
D3 = os.path.join(DATA, "d3")
os.makedirs(D3, exist_ok=True)
IGF = ["IGF2BP1", "IGF2BP2", "IGF2BP3"]
report = {}

def zscore_expr(expr_df):
    """基因内 z 化（列=样本）。"""
    v = expr_df.values.astype(float)
    mu = v.mean(axis=1, keepdims=True)
    sd = v.std(axis=1, ddof=1, keepdims=True)
    sd[sd == 0] = np.nan
    return pd.DataFrame((v - mu) / sd, index=expr_df.index, columns=expr_df.columns)

def igf_rows(z_df, sample_ids):
    out = {}
    for g in IGF:
        if g not in z_df.index:
            raise RuntimeError(f"{g} missing in expression matrix")
        vals = [float(z_df.loc[g, s]) for s in sample_ids]
        out[f"{g}_z"] = vals[0] if len(vals) == 1 else vals
    return out

# ---------- 1) GSE84437 (n=433, OS 月, log2(x+1)) ----------
print("== GSE84437 ==")
titles, chars = [], []
with gzip.open(os.path.join(DATA, "GSE84437_series_matrix.txt.gz"), "rt", encoding="utf-8", errors="ignore") as f:
    sample_titles = None
    for line in f:
        if line.startswith("!Sample_title"):
            sample_titles = [t.strip().strip('"') for t in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            chars.append([t.strip().strip('"') for t in line.rstrip("\n").split("\t")[1:]])
        elif line.startswith("!series_matrix_table_end"):
            break
meta = {}
for k in sample_titles:
    meta[k] = {}
for row in chars:
    for i, v in enumerate(row):
        k = sample_titles[i]
        if v.startswith("age:"):
            meta[k]["age"] = float(re.search(r"age:\s*([\d.]+)", v).group(1))
        elif v.startswith("Sex:"):
            meta[k]["sex"] = v.split(":", 1)[1].strip().lower()
        elif v.startswith("death:"):
            meta[k]["death"] = int(float(v.split(":", 1)[1].strip()))
        elif v.startswith("duration overall survival:"):
            meta[k]["os_months"] = float(v.split(":", 1)[1].strip())
        elif v.startswith("ptstage:"):
            meta[k]["pt"] = v.split(":", 1)[1].strip()
        elif v.startswith("pnstage:"):
            meta[k]["pn"] = v.split(":", 1)[1].strip()
expr = pd.read_csv(os.path.join(D1, "GSE84437_expr_genes.tsv"), sep="\t", index_col=0)
expr.columns = [c.strip() for c in expr.columns]
samples = [c for c in expr.columns if c in meta]
print(f"samples matched: {len(samples)}")
missing_meta = [c for c in samples if any(f not in meta[c] for f in ["age", "sex", "death", "os_months", "pt", "pn"])]
print(f"missing metadata: {len(missing_meta)}")
expr_tr = np.log2(expr[samples].astype(float) + 1.0)
z = zscore_expr(expr_tr)
rows = []
for s in samples:
    m = meta[s]
    rows.append(dict(
        sample_id=s, OS_time_days=m["os_months"], OS_event=m["death"],
        age_gt65=int(m["age"] > 65), sex_male=int(m["sex"] == "male"),
        pT_high=int(m["pt"] in ("T3", "T4")), pN_pos=int(m["pn"] not in ("N0",)),
        **igf_rows(z, [s]),
        IGF2BP1_raw=float(expr_tr.loc["IGF2BP1", s]), IGF2BP2_raw=float(expr_tr.loc["IGF2BP2", s]), IGF2BP3_raw=float(expr_tr.loc["IGF2BP3", s]),
    ))
c84437 = pd.DataFrame(rows)
c84437.to_csv(os.path.join(D3, "cohort_84437.tsv"), sep="\t", index=False)
report["GSE84437"] = dict(n=len(c84437), events=int(c84437.OS_event.sum()),
    os_range=[float(c84437.OS_time_days.min()), float(c84437.OS_time_days.max())],
    cov_missing=int(c84437[["age_gt65", "sex_male", "pT_high", "pN_pos"]].isna().sum().sum()),
    z_range=[round(float(min(c84437.IGF2BP1_z.min(), c84437.IGF2BP2_z.min(), c84437.IGF2BP3_z.min())), 2),
             round(float(max(c84437.IGF2BP1_z.max(), c84437.IGF2BP2_z.max(), c84437.IGF2BP3_z.max())), 2)],
    transform="log2(x+1)")
print(json.dumps(report["GSE84437"], indent=1))

# ---------- 2) GSE62254 / ACRG (n=300, 不变换) ----------
print("== GSE62254/ACRG ==")
clin = pd.read_csv(os.path.join(D1, "gse62254_clinical_os.tsv"), sep="\t")
expr = pd.read_csv(os.path.join(D1, "GSE62254_expr_genes.tsv"), sep="\t", index_col=0)
expr.columns = [c.strip() for c in expr.columns]
clin["title"] = clin["title"].str.strip()
samples = [c for c in expr.columns if c in set(clin["title"])]
print(f"samples matched: {len(samples)}")
clin_idx = clin.set_index("title")
z = zscore_expr(expr[samples].astype(float))
rows = []
for s in samples:
    m = clin_idx.loc[s]
    rows.append(dict(
        sample_id=s, OS_time_days=float(m["OS_months"]), OS_event=int(float(m["OS_event_author"])),
        age_gt65=int(float(m["age"]) > 65), sex_male=int(str(m["sex"]).upper().startswith("M")),
        stage_III_IV=int(str(m["pStage"]).strip() in ("III", "IV")),
        **igf_rows(z, [s]),
        IGF2BP1_raw=float(expr.loc["IGF2BP1", s]), IGF2BP2_raw=float(expr.loc["IGF2BP2", s]), IGF2BP3_raw=float(expr.loc["IGF2BP3", s]),
    ))
c62254 = pd.DataFrame(rows)
c62254.to_csv(os.path.join(D3, "cohort_62254.tsv"), sep="\t", index=False)
report["GSE62254"] = dict(n=len(c62254), events=int(c62254.OS_event.sum()),
    os_range=[float(c62254.OS_time_days.min()), float(c62254.OS_time_days.max())],
    cov_missing=int(c62254[["age_gt65", "sex_male", "stage_III_IV"]].isna().sum().sum()),
    z_range=[round(float(min(c62254.IGF2BP1_z.min(), c62254.IGF2BP2_z.min(), c62254.IGF2BP3_z.min())), 2),
             round(float(max(c62254.IGF2BP1_z.max(), c62254.IGF2BP2_z.max(), c62254.IGF2BP3_z.max())), 2)],
    transform="none (stored scale, per frozen rule)")
print(json.dumps(report["GSE62254"], indent=1))

# ---------- 3) GSE15459 (n=192, log2(x+1)) ----------
print("== GSE15459 ==")
import xlrd
wb = xlrd.open_workbook(os.path.join(DATA, "GSE15459_outcome.xls"))
sh = wb.sheet_by_index(0)
out = {}
for r in range(1, sh.nrows):
    cel = str(sh.cell_value(r, 2)).strip().upper().replace(".CEL", "")
    if not cel:
        continue
    out[cel] = dict(
        os_months=float(sh.cell_value(r, 8)),
        event=int(float(sh.cell_value(r, 9))),
        age=float(sh.cell_value(r, 4)),
        sex=str(sh.cell_value(r, 5)).strip().lower(),
        stage=str(sh.cell_value(r, 7)).strip(),
    )
expr = pd.read_csv(os.path.join(D1, "GSE15459_expr_genes.tsv"), sep="\t", index_col=0)
expr.columns = [c.strip() for c in expr.columns]
kept, excluded = [], []
for c in expr.columns:
    base = c.replace(" [EXCLUDED]", "").strip()
    (excluded if "[EXCLUDED]" in c else kept).append((c, base))
print(f"expr cols: {len(expr.columns)} | excluded-marked: {len(excluded)} | kept-marked: {len(kept)}")
samples = [(c, base) for c, base in kept if base in out]
print(f"samples matched with outcome: {len(samples)}")
expr_kept = expr[[c for c, b in samples]]
expr_tr = np.log2(expr_kept.astype(float) + 1.0)
z = zscore_expr(expr_tr)
z.columns = [b for c, b in samples]
rows = []
for c, base in samples:
    m = out[base]
    rows.append(dict(
        sample_id=base, OS_time_days=m["os_months"], OS_event=m["event"],
        age_gt65=int(m["age"] > 65), sex_male=int(m["sex"] == "male"),
        stage_III_IV=int(m["stage"] in ("3.0", "4.0", "3", "4")),
        **igf_rows(z, [base]),
        IGF2BP1_raw=float(expr_tr.loc["IGF2BP1", c]), IGF2BP2_raw=float(expr_tr.loc["IGF2BP2", c]), IGF2BP3_raw=float(expr_tr.loc["IGF2BP3", c]),
    ))
c15459 = pd.DataFrame(rows)
c15459.to_csv(os.path.join(D3, "cohort_15459.tsv"), sep="\t", index=False)
report["GSE15459"] = dict(n=len(c15459), events=int(c15459.OS_event.sum()),
    excluded_dropped=len(excluded), outcome_rows=len(out),
    os_range=[float(c15459.OS_time_days.min()), float(c15459.OS_time_days.max())],
    cov_missing=int(c15459[["age_gt65", "sex_male", "stage_III_IV"]].isna().sum().sum()),
    z_range=[round(float(min(c15459.IGF2BP1_z.min(), c15459.IGF2BP2_z.min(), c15459.IGF2BP3_z.min())), 2),
             round(float(max(c15459.IGF2BP1_z.max(), c15459.IGF2BP2_z.max(), c15459.IGF2BP3_z.max())), 2)],
    transform="log2(x+1)")
print(json.dumps(report["GSE15459"], indent=1))

json.dump(report, open(os.path.join(D3, "d6_validation_report.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print("D6 DONE ->", D3)
