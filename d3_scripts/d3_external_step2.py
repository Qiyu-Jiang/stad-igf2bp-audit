# D7+D8 v2: 外部 9 检验族 — 预设口径 = M3 三基因同时进入（冻结计划 P3 / 模板 §2.7）
# 每队列一次拟合 [BP1_z, BP2_z, BP3_z] + covs，各取一行 -> 9 检验；BH 9 检验族
# 单基因版另存 external_single_gene_sensitivity.tsv（SI 补充，不入族）
# KM 中位分组 = 描述性、未校正、不入任何族（v2 对账 §3）
# OS=0 保留于主口径（与 v2 审查复算数一致），SI 敏感性 = 剔除 OS=0 重跑联合模型
# 本文件替代 d3_external_step2.py（v1 单基因版归档为 d3_external_step2_v1_single_gene_archive.py）
import os, json
import pandas as pd
import numpy as np
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test

DATA = r"C:\Users\Administrator\stad_audit_data"
D3 = os.path.join(DATA, "d3")
IGF = ["IGF2BP1", "IGF2BP2", "IGF2BP3"]

COVS = {
    "GSE84437": ["age_gt65", "sex_male", "pT_high", "pN_pos"],
    "GSE62254": ["age_gt65", "sex_male", "stage_III_IV"],
    "GSE15459": ["age_gt65", "sex_male", "stage_III_IV"],
}
FILES = {"GSE84437": "cohort_84437.tsv", "GSE62254": "cohort_62254.tsv", "GSE15459": "cohort_15459.tsv"}

def bh(pvals):
    n = len(pvals)
    order = np.argsort(pvals)
    ranked = np.asarray(pvals)[order]
    qs = ranked * n / (np.arange(n) + 1)
    qs = np.minimum.accumulate(qs[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(qs, 1.0)
    return out

# ---------- 主口径: 三基因同时（M3 预设） ----------
rows, rows_sens0 = [], []
km_rows = []
for cohort, fn in FILES.items():
    df = pd.read_csv(os.path.join(D3, fn), sep="\t")
    covs = COVS[cohort]
    cols = ["OS_time_days", "OS_event"] + [f"{g}_z" for g in IGF] + covs
    d = df[cols].dropna().copy()
    try:
        cph = CoxPHFitter()
        cph.fit(d, duration_col="OS_time_days", event_col="OS_event")
        for g in IGF:
            s = cph.summary.loc[f"{g}_z"]
            rows.append(dict(cohort=cohort, gene=g, n=len(d), events=int(d.OS_event.sum()),
                             HR_per_SD=float(s["exp(coef)"]),
                             CI_low=float(s["exp(coef) lower 95%"]),
                             CI_high=float(s["exp(coef) upper 95%"]),
                             p=float(s["p"]), spec="M3_joint_3genes", note=""))
    except Exception as ex:
        for g in IGF:
            rows.append(dict(cohort=cohort, gene=g, n=len(d), events=int(d.OS_event.sum()),
                             HR_per_SD=np.nan, CI_low=np.nan, CI_high=np.nan, p=1.0,
                             spec="M3_joint_3genes", note=f"non-estimable: {type(ex).__name__}"))
    # SI 敏感性: 剔除 OS=0 重跑
    d0 = d[d.OS_time_days > 0]
    n_zero = len(d) - len(d0)
    try:
        cph0 = CoxPHFitter()
        cph0.fit(d0, duration_col="OS_time_days", event_col="OS_event")
        for g in IGF:
            s = cph0.summary.loc[f"{g}_z"]
            rows_sens0.append(dict(cohort=cohort, gene=g, n=len(d0), zero_os_excluded=n_zero,
                                   HR_per_SD=float(s["exp(coef)"]),
                                   CI_low=float(s["exp(coef) lower 95%"]),
                                   CI_high=float(s["exp(coef) upper 95%"]),
                                   p=float(s["p"])))
    except Exception as ex:
        for g in IGF:
            rows_sens0.append(dict(cohort=cohort, gene=g, n=len(d0), zero_os_excluded=n_zero,
                                   HR_per_SD=np.nan, CI_low=np.nan, CI_high=np.nan, p=1.0))
    # KM 描述性（中位分组, 不入族）
    for g in IGF:
        med = df[f"{g}_z"].median()
        hi_g = df[f"{g}_z"] > med
        a = df[hi_g]; b = df[~hi_g]
        lr = logrank_test(a.OS_time_days, b.OS_time_days, a.OS_event, b.OS_event)
        km_rows.append(dict(cohort=cohort, gene=g, split="median_descriptive",
                            n_hi=int(hi_g.sum()), ev_hi=int(a.OS_event.sum()),
                            n_lo=int((~hi_g).sum()), ev_lo=int(b.OS_event.sum()),
                            logrank_p_descriptive=float(lr.p_value),
                            note="descriptive only, unadjusted, not in any family"))

# ---------- 敏感性: 单基因（SI 补充） ----------
rows_single = []
for cohort, fn in FILES.items():
    df = pd.read_csv(os.path.join(D3, fn), sep="\t")
    covs = COVS[cohort]
    for g in IGF:
        d = df[["OS_time_days", "OS_event", f"{g}_z"] + covs].dropna().copy()
        try:
            cph = CoxPHFitter()
            cph.fit(d, duration_col="OS_time_days", event_col="OS_event")
            s = cph.summary.loc[f"{g}_z"]
            rows_single.append(dict(cohort=cohort, gene=g, n=len(d), events=int(d.OS_event.sum()),
                                    HR_per_SD=float(s["exp(coef)"]),
                                    CI_low=float(s["exp(coef) lower 95%"]),
                                    CI_high=float(s["exp(coef) upper 95%"]),
                                    p=float(s["p"]), spec="single_gene_sensitivity"))
        except Exception as ex:
            rows_single.append(dict(cohort=cohort, gene=g, n=len(d), events=int(d.OS_event.sum()),
                                    HR_per_SD=np.nan, CI_low=np.nan, CI_high=np.nan, p=1.0,
                                    spec="single_gene_sensitivity"))

cox = pd.DataFrame(rows)
cox["q_BH_9test"] = bh(cox["p"].values)
cox.to_csv(os.path.join(D3, "external_cox_9test.tsv"), sep="\t", index=False)
single = pd.DataFrame(rows_single)
single.to_csv(os.path.join(D3, "external_single_gene_sensitivity.tsv"), sep="\t", index=False)
sens0 = pd.DataFrame(rows_sens0)
sens0.to_csv(os.path.join(D3, "external_zero_os_sensitivity.tsv"), sep="\t", index=False)
km = pd.DataFrame(km_rows)
km.to_csv(os.path.join(D3, "external_km_descriptive.tsv"), sep="\t", index=False)
if os.path.exists(os.path.join(D3, "external_km_logrank.tsv")):
    os.remove(os.path.join(D3, "external_km_logrank.tsv"))

print("=== 主口径 M3 三基因同时（9 检验族）===")
print(cox.to_string(index=False))
print()
print("=== SI 敏感性: 单基因 ===")
print(single.to_string(index=False))
print()
print("=== SI 敏感性: 剔除 OS=0（联合模型）===")
print(sens0.to_string(index=False))
print()
print("=== KM 描述性 ===")
print(km.to_string(index=False))
json.dump({"nine_test_family": cox.to_dict(orient="records"),
           "BH_family": "9 tests (3 cohorts x 3 genes, M3 joint three-gene model per frozen plan P3 / template Sec 2.7, cohort-specific covariates, Efron)",
           "sensitivities": {"single_gene": single.to_dict(orient="records"),
                             "zero_os_excluded": sens0.to_dict(orient="records")},
           "non_estimable_rule": "p=1 enters BH denominator (locked before fitting)"},
          open(os.path.join(D3, "external_9test_results.json"), "w", encoding="utf-8"), indent=1)
print("D7+D8 v2 DONE")
