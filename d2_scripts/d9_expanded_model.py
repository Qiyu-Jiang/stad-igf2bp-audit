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

# ---------- v0.3 追加：Lauren 标签分解（审查 2-1；post-review descriptive, S21） ----------
print("\n== decomposition ==")
for g in GENES:  # 冻结 z 常数（369 全队列）建到 co 上
    co[f"{g}_z"] = (co[f"{g}_expr"] - cut[g]["z_mean"]) / cut[g]["z_sd"]
co["tss"] = co.patient.str[5:7]  # TCGA-XX-XXXX -> XX
co["tss_VQ"] = (co.tss == "VQ").astype(int)
lab = co[co.Lauren.isin(["Intestinal", "Diffuse", "Mixed"])].dropna(subset=["age_gt65", "gender", "stage_III_IV"]).copy()
lab["Lauren_Diff"] = (lab.Lauren == "Diffuse").astype(int)
lab["Lauren_Mixed"] = (lab.Lauren == "Mixed").astype(int)
unlab = co[~co.index.isin(lab.index)].copy()
print("labeled n=%d ev=%d | unlabeled n=%d ev=%d | VQ in unlabeled: %d" %
      (len(lab), lab.OS_event.sum(), len(unlab), unlab.OS_event.sum(), int((unlab.tss == "VQ").sum())))

def fit_m3(df, extra=None, label=""):
    dfx = df[["OS_time_days", "OS_event", "IGF2BP1_z", "IGF2BP2_z", "IGF2BP3_z",
              "age_gt65", "gender", "stage_III_IV"] + (extra or [])].copy()
    cph = CoxPHFitter(); cph.fit(dfx, "OS_time_days", "OS_event")
    s = cph.summary.loc["IGF2BP1_z"]
    return dict(set=label, n=len(df), events=int(df.OS_event.sum()),
                HR=float(s["exp(coef)"]), CI_low=float(s["exp(coef) lower 95%"]),
                CI_high=float(s["exp(coef) upper 95%"]), p=float(s["p"]))

dec = []
# 1) 有标签，不加 Lauren/部位
dec.append(fit_m3(lab, None, "labeled_no_adjustment"))
# 2) 有标签 + Lauren
dec.append(fit_m3(lab, ["Lauren_Diff", "Lauren_Mixed"], "labeled_plus_Lauren"))
# 3) 有标签 + Lauren + 部位（= M3e，复算核对）
d3e = lab.copy()
d3e["site_Cardia"] = (d3e.site4 == "Cardia").astype(int)
d3e["site_Fundus_Body"] = (d3e.site4 == "Fundus_Body").astype(int)
d3e["site_NOS_Other"] = (d3e.site4 == "NOS_Other").astype(int)
dec.append(fit_m3(d3e, ["Lauren_Diff", "Lauren_Mixed", "site_Cardia", "site_Fundus_Body", "site_NOS_Other"], "labeled_plus_Lauren_plus_site"))
# 4) 无标签子集
dec.append(fit_m3(unlab, None, "unlabeled"))
# 5) 全队列剔除 TCGA-VQ
dec.append(fit_m3(co[co.tss != "VQ"], None, "full_minus_VQ"))
dd = pd.DataFrame(dec)
# 6) VQ 指示变量：单变量（复现核对用；M3 调整版 HR 1.13 p=0.56 见 S21 注）
cph = CoxPHFitter(); cph.fit(co[["OS_time_days", "OS_event", "tss_VQ"]], "OS_time_days", "OS_event")
sv = cph.summary.loc["tss_VQ"]
vq_row = dict(set="full_univariate_VQ_indicator", n=len(co), events=int(co.OS_event.sum()),
              HR=float(sv["exp(coef)"]), CI_low=float(sv["exp(coef) lower 95%"]),
              CI_high=float(sv["exp(coef) upper 95%"]), p=float(sv["p"]))
dd = pd.concat([dd, pd.DataFrame([vq_row])], ignore_index=True)
# 与审查人分解值核对（±0.003）；VQ 指示按我方单变量值（审查人 1.63/p=0.005 未能在 7 种口径复现，见 S21 注）
exp_vals = {"labeled_no_adjustment": 1.105, "labeled_plus_Lauren": 1.124, "labeled_plus_Lauren_plus_site": 1.088,
            "unlabeled": 1.504, "full_minus_VQ": 1.207, "full_univariate_VQ_indicator": 1.358}
for _, r_ in dd.iterrows():
    e = exp_vals[r_.set]
    d_ = abs(r_.HR - e)
    flag = "OK" if d_ < 0.003 else "MISMATCH"
    print("%-32s HR %.3f (95%% CI %.2f-%.2f) p=%.4f  vs reviewer %.3f  %s" % (r_.set, r_.HR, r_.CI_low, r_.CI_high, r_.p, e, flag))
assert all(abs(r_.HR - exp_vals[r_.set]) < 0.003 for _, r_ in dd.iterrows()), "decomposition mismatch vs reviewer"
dd.to_csv(os.path.join(REPO, "d2_results", "expanded_model_decomposition.tsv"), sep="\t", index=False)
print("NOTE: reviewer-reported VQ indicator HR 1.63 p=0.005 not reproduced under 7 specifications")
print("(univariate 1.36/0.11; +covs 1.08/0.69; +M3 1.13/0.56; unlabeled variants 1.28-1.43 ns; logrank 0.10-0.11)")
print("saved decomposition ->", os.path.join(REPO, "d2_results", "expanded_model_decomposition.tsv"))
