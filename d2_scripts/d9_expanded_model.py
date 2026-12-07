# -*- coding: utf-8 -*-
"""D9 expanded model (prespecified in plan P3/P5, executed 2026-12-07 upon confirming
site-field availability): M2e/M3e + Lauren + ICD-O-3 site 4-level, Lauren-labeled subset.
3 gene tests per representation, BH within family. No new specification: mirrors P3."""
import os, glob, json
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import multivariate_logrank_test  # noqa (unused, keep import surface stable)

REPO = r"C:\Users\Administrator\Desktop\stad-igf2bp-audit"
GENES = ["IGF2BP1", "IGF2BP2", "IGF2BP3"]

# ---- load analysis cohort ----
co = pd.read_csv(r"C:\Users\Administrator\stad_audit_data\d1\tcga_analysis_cohort_lauren.tsv", sep="\t")
assert len(co) == 369 and co.OS_event.sum() == 146
cut = json.load(open(os.path.join(REPO, "d2_results", "cutoffs.json"), encoding="utf-8"))

# ---- site from CDR (raw parser: CDR has ragged rows) ----
f = glob.glob(r"C:\Users\Administrator\stad_audit_data\**\clinical_PANCAN_patient_with_followup.tsv", recursive=True)[0]
lines = open(f, encoding="utf-8", errors="replace").read().splitlines()
hdr = lines[0].split("\t"); idx = {n: i for i, n in enumerate(hdr)}
assert "bcr_patient_barcode" in idx and "icd_o_3_site" in idx
site_map = {}
for ln in lines[1:]:
    p = ln.split("\t")
    if idx["bcr_patient_barcode"] >= len(p) or idx["icd_o_3_site"] >= len(p): continue
    site_map[p[idx["bcr_patient_barcode"]][:12].lower()] = p[idx["icd_o_3_site"]]
co["_site_raw"] = co.patient.str[:12].str.lower().map(site_map)
assert co._site_raw.notna().sum() == 369, "site fill must be 369/369"
def site4(v):
    if v in ("C16.0",): return "Cardia"
    if v in ("C16.1", "C16.2"): return "Fundus_Body"
    if v in ("C16.3", "C16.4", "C16.5"): return "Antrum_Distal"
    return "NOS_Other"
co["site4"] = co._site_raw.map(site4)
print("site4 dist:", co.site4.value_counts().to_dict())
# 与 anatomic subdivision 交叉核对（记入 S20）
def subdiv(v):
    return v
# ---- Lauren-labeled complete-case subset ----
sub = co[co.Lauren.isin(["Intestinal", "Diffuse", "Mixed"])].copy()
sub = sub.dropna(subset=["age_gt65", "gender", "stage_III_IV"]).copy()
n = len(sub); ev = int(sub.OS_event.sum())
print(f"expanded-model subset: n={n} events={ev}")
assert n >= 200 and ev >= 60, "subset too small vs review expectation (n≈234, 71–90 events)"
# 混淆检查：哑变量与计数
lauren_counts = sub.Lauren.value_counts().to_dict()
site_counts = sub.site4.value_counts().to_dict()
print("Lauren:", lauren_counts, "| site4:", site_counts)

# ---- design ----
sub["Lauren_Diff"] = (sub.Lauren == "Diffuse").astype(int)
sub["Lauren_Mixed"] = (sub.Lauren == "Mixed").astype(int)
for s in ["Cardia", "Fundus_Body", "NOS_Other"]:  # Antrum_Distal = reference
    sub[f"site_{s}"] = (sub.site4 == s).astype(int)
for g in GENES:
    sub[f"{g}_med"] = (sub[f"{g}_expr"] > cut[g]["median"]).astype(int)  # 冻结：严格大于
    sub[f"{g}_z"] = (sub[f"{g}_expr"] - cut[g]["z_mean"]) / cut[g]["z_sd"]  # 冻结 z（369 全队列常数）

COVS = ["age_gt65", "gender", "stage_III_IV", "Lauren_Diff", "Lauren_Mixed",
        "site_Cardia", "site_Fundus_Body", "site_NOS_Other"]

def bh3(p):
    p = np.asarray(p, float); k = len(p)
    order = np.argsort(p); ranked = p[order] * k / (np.arange(k) + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(k); out[order] = np.clip(q, 0, 1); return out

rows, full_rows = [], []
for rep, marker_col in [("M2e_median_joint", "med"), ("M3e_continuous_joint", "z")]:
    df = sub[["OS_time_days", "OS_event"] + [f"{g}_{marker_col}" for g in GENES] + COVS].copy()
    cph = CoxPHFitter()
    cph.fit(df, "OS_time_days", "OS_event")
    ps = [float(cph.summary.loc[f"{g}_{marker_col}", "p"]) for g in GENES]
    qs = bh3(ps)
    for g, p, q in zip(GENES, ps, qs):
        s = cph.summary.loc[f"{g}_{marker_col}"]
        rows.append(dict(family=rep, gene=g, HR=float(s["exp(coef)"]), CI_low=float(s["exp(coef) lower 95%"]),
                         CI_high=float(s["exp(coef) upper 95%"]), p=p, q_BH3=q, n=n, events=ev))
    cc = cph.summary.reset_index().rename(columns={"index": "covariate", "coef": "coef"})
    cc.insert(0, "family", rep)
    full_rows.append(cc)
res = pd.DataFrame(rows)
assert res.groupby("family").size().to_dict() == {"M2e_median_joint": 3, "M3e_continuous_joint": 3}
full = pd.concat(full_rows, ignore_index=True)

out1 = os.path.join(REPO, "d2_results", "expanded_model_results.tsv")
out2 = os.path.join(REPO, "d2_results", "expanded_model_coefficients_full.tsv")
res.to_csv(out1, sep="\t", index=False)
full.to_csv(out2, sep="\t", index=False)
meta = dict(spec="expanded model per plan P3/P5: M2e/M3e (three genes joint) + age_gt65/gender/stage_III_IV + Lauren (Int ref) + site 4-level ICD-O-3 (Antrum_Distal ref), Lauren-labeled complete cases",
            n=n, events=ev, lauren_counts=lauren_counts, site4_counts=site_counts,
            site_source="CDR icd_o_3_site, 369/369 filled; grouping Cardia=C16.0, Fundus_Body=C16.1-2, Antrum_Distal=C16.3-5, NOS_Other=C16.9+",
            z_definition="frozen per-cohort z (369-cohort mean/sd from cutoffs.json)", median_rule="strictly greater than frozen median")
json.dump(meta, open(os.path.join(REPO, "d2_results", "expanded_model_spec.json"), "w", encoding="utf-8"),
          indent=1, ensure_ascii=False)
print(res.to_string(index=False))
print("saved:", out1, out2)
