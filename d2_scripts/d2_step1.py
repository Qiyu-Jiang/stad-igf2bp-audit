# D2 Step1: 主臂三模型阶梯 + KM/log-rank 族（01c P3/P5 冻结口径）
import os, json
import pandas as pd
import numpy as np
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test

DATA = r"C:\Users\Administrator\stad_audit_data"
D1 = os.path.join(DATA, "d1")
D2 = os.path.join(DATA, "d2")
os.makedirs(D2, exist_ok=True)
IGF = ["IGF2BP1", "IGF2BP2", "IGF2BP3"]
COVS = ["age_gt65", "gender", "stage_III_IV"]   # v1.2.1 修订：吸烟史三源缺失，剔除（数据可得性触发）

cc = pd.read_csv(os.path.join(D1, "tcga_analysis_cohort_lauren.tsv"), sep="\t")
for c in COVS + ["OS_event", "PFI_event"]:
    cc[c] = cc[c].astype(float)
for c in ["OS_time_days", "PFI_time_days"] + [f"{g}_expr" for g in IGF]:
    cc[c] = pd.to_numeric(cc[c], errors="coerce")

def bh(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.minimum(q, 1.0)
    out = np.empty(n)
    out[order] = q
    return out

# ---- 中位分组（结局无关，分析队列内中位）----
cutoffs = {g: float(cc[f"{g}_expr"].median()) for g in IGF}
for g in IGF:
    cc[f"{g}_med"] = (cc[f"{g}_expr"] > cutoffs[g]).astype(float)
    z = (cc[f"{g}_expr"] - cc[f"{g}_expr"].mean()) / cc[f"{g}_expr"].std(ddof=1)
    cc[f"{g}_z"] = z

def fit_cox(df, covs, duration="OS_time_days", event="OS_event"):
    cph = CoxPHFitter()
    cph.fit(df[["OS_time_days", "OS_event"] + covs], duration_col="OS_time_days", event_col="OS_event")
    return cph

def hr_row(cph, term):
    s = cph.summary.loc[term]
    return dict(HR=float(np.exp(s["coef"])), CI_low=float(s["coef lower 95%"]) if "coef lower 95%" in s else float(np.exp(s["coef lower 95%"])),
                CI_high=float(np.exp(s["coef upper 95%"])), p=float(s["p"]), n=int(cph._n_examples), events=int(cc_fit["OS_event"].sum()))

rows = []
fit_base = cc.dropna(subset=[f"{g}_med" for g in IGF] + COVS + ["OS_time_days", "OS_event"])

# ---- M2：三基因同时进入（模板主模型）----
df_m2 = fit_base[[f"{g}_med" for g in IGF] + COVS + ["OS_time_days", "OS_event"]].copy()
cph_m2 = fit_cox(df_m2, [f"{g}_med" for g in IGF] + COVS)
p_m2 = [float(cph_m2.summary.loc[f"{g}_med", "p"]) for g in IGF]
q_m2 = bh(p_m2)
for g, p, q in zip(IGF, p_m2, q_m2):
    s = cph_m2.summary.loc[f"{g}_med"]
    rows.append(dict(family="M2_primary", gene=g, term=f"{g}_med", HR=float(np.exp(s["coef"])),
                     CI_low=float(np.exp(s["coef lower 95%"])), CI_high=float(np.exp(s["coef upper 95%"])),
                     p=p, q=q, n=len(df_m2), events=int(df_m2["OS_event"].sum())))
cph_m2.summary.to_csv(os.path.join(D2, "m2_primary_cox_full.tsv"), sep="\t")

# ---- M1：单基因 + 4 协变量 ----
p_m1 = []
for g in IGF:
    df_m1 = fit_base[[f"{g}_med"] + COVS + ["OS_time_days", "OS_event"]].copy()
    cph = fit_cox(df_m1, [f"{g}_med"] + COVS)
    p = float(cph.summary.loc[f"{g}_med", "p"]); p_m1.append(p)
    s = cph.summary.loc[f"{g}_med"]
    rows.append(dict(family="M1_single", gene=g, term=f"{g}_med", HR=float(np.exp(s["coef"])),
                     CI_low=float(np.exp(s["coef lower 95%"])), CI_high=float(np.exp(s["coef upper 95%"])),
                     p=p, q=float("nan"), n=len(df_m1), events=int(df_m1["OS_event"].sum())))
for r_ in rows:
    if r_["family"] == "M1_single":
        pass
q_m1 = bh(p_m1)
k = 0
for r_ in rows:
    if r_["family"] == "M1_single":
        r_["q"] = float(q_m1[k]); k += 1

# ---- M3：连续 per SD（三基因同时）----
df_m3 = fit_base[[f"{g}_z" for g in IGF] + COVS + ["OS_time_days", "OS_event"]].copy()
cph_m3 = fit_cox(df_m3, [f"{g}_z" for g in IGF] + COVS)
p_m3 = [float(cph_m3.summary.loc[f"{g}_z", "p"]) for g in IGF]
q_m3 = bh(p_m3)
for g, p, q in zip(IGF, p_m3, q_m3):
    s = cph_m3.summary.loc[f"{g}_z"]
    rows.append(dict(family="M3_continuous", gene=g, term=f"{g}_z", HR=float(np.exp(s["coef"])),
                     CI_low=float(np.exp(s["coef lower 95%"])), CI_high=float(np.exp(s["coef upper 95%"])),
                     p=p, q=q, n=len(df_m3), events=int(df_m3["OS_event"].sum())))
cph_m3.summary.to_csv(os.path.join(D2, "m3_continuous_cox_full.tsv"), sep="\t")

# ---- KM/log-rank：OS（中位分组）----
km_rows = []
p_os = []
for g in IGF:
    hi = cc[cc[f"{g}_med"] == 1]
    lo = cc[cc[f"{g}_med"] == 0]
    lr = logrank_test(hi["OS_time_days"], lo["OS_time_days"], event_observed_A=hi["OS_event"], event_observed_B=lo["OS_event"])
    p = float(lr.p_value); p_os.append(p)
    km_rows.append(dict(family="KM_OS", gene=g, endpoint="OS", cutoff=cutoffs[g],
                        n_high=len(hi), ev_high=int(hi["OS_event"].sum()), n_low=len(lo), ev_low=int(lo["OS_event"].sum()), p=p))
q_os = bh(p_os)
for i, r_ in enumerate(km_rows):
    r_["q"] = float(q_os[i])

# ---- KM/log-rank：PFI ----
cc_pfi = cc.dropna(subset=["PFI_time_days", "PFI_event"]).copy()
p_pfi = []
for g in IGF:
    hi = cc_pfi[cc_pfi[f"{g}_med"] == 1]
    lo = cc_pfi[cc_pfi[f"{g}_med"] == 0]
    lr = logrank_test(hi["PFI_time_days"], lo["PFI_time_days"], event_observed_A=hi["PFI_event"], event_observed_B=lo["PFI_event"])
    p = float(lr.p_value); p_pfi.append(p)
    km_rows.append(dict(family="KM_PFI", gene=g, endpoint="PFI", cutoff=cutoffs[g],
                        n_high=len(hi), ev_high=int(hi["PFI_event"].sum()), n_low=len(lo), ev_low=int(lo["PFI_event"].sum()), p=p))
q_pfi = bh(p_pfi)
k = 0
for r_ in km_rows:
    if r_["family"] == "KM_PFI":
        r_["q"] = float(q_pfi[k]); k += 1
for i, r_ in enumerate(km_rows):
    if r_["family"] == "KM_OS":
        r_["q"] = float(q_os[i])

res = pd.DataFrame(rows)
km = pd.DataFrame(km_rows)
res.to_csv(os.path.join(D2, "cox_ladder_results.tsv"), sep="\t", index=False)
km.to_csv(os.path.join(D2, "km_logrank_results.tsv"), sep="\t", index=False)
with open(os.path.join(D2, "cutoffs.json"), "w") as f:
    json.dump({g: {"median": cutoffs[g], "z_mean": float(cc[f"{g}_expr"].mean()), "z_sd": float(cc[f"{g}_expr"].std(ddof=1))} for g in IGF}, f, indent=1)

print(json.dumps({
    "n_analytic": len(fit_base), "events": int(fit_base["OS_event"].sum()),
    "cutoffs": cutoffs,
    "M2": {g: dict(HR=round(np.exp(cph_m2.summary.loc[f"{g}_med","coef"]),3), p=round(p,4), q=round(q,4)) for g,p,q in zip(IGF,p_m2,q_m2)},
    "M1": {g: dict(HR=round(np.exp(cph_m2.summary.loc[f"{g}_med","coef"]),3)) for g in IGF} | {},
    "M1_rows": [{g_: r_[g_] for g_ in ("gene","HR","CI_low","CI_high","p","q")} for r_ in rows if r_["family"]=="M1_single"],
    "M3": [{g_: r_[g_] for g_ in ("gene","HR","CI_low","CI_high","p","q")} for r_ in rows if r_["family"]=="M3_continuous"],
    "KM_OS": km_rows[:3], "KM_PFI": km_rows[3:],
}, ensure_ascii=False, indent=1, default=str))
