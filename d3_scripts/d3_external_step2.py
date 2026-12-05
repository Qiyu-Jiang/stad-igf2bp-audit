# D7+D8: 外部 9 检验族 (3 队列 x 3 基因, M3 连续 per-SD, 各队列可得协变量) + KM 描述 + BH + TCGA 方向对照
# 不可估规则: 收敛失败 -> p=1 仅入 BH 分母 (拟合前锁定)
import os, json
import pandas as pd
import numpy as np
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from scipy.stats import chi2 as _c2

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

rows, km_rows = [], []
for cohort, fn in FILES.items():
    df = pd.read_csv(os.path.join(D3, fn), sep="\t")
    covs = COVS[cohort]
    for g in IGF:
        cols = ["OS_time_days", "OS_event", f"{g}_z"] + covs
        d = df[cols].dropna().copy()
        try:
            cph = CoxPHFitter()
            cph.fit(d, duration_col="OS_time_days", event_col="OS_event")
            s = cph.summary.loc[f"{g}_z"]
            hr, lo, hi = float(np.exp(s["coef"])), float(s["coef lower 95%"]), float(s["coef upper 95%"])
            # lifelines summary gives exp(coef) CI already as lower/upper of hazard ratio
            hr, lo, hi = float(s["exp(coef)"]), float(s["exp(coef) lower 95%"]), float(s["exp(coef) upper 95%"])
            p = float(s["p"])
            rows.append(dict(cohort=cohort, gene=g, n=len(d), events=int(d.OS_event.sum()),
                             HR_per_SD=hr, CI_low=lo, CI_high=hi, p=p, note=""))
        except Exception as ex:
            rows.append(dict(cohort=cohort, gene=g, n=len(d), events=int(d.OS_event.sum()),
                             HR_per_SD=np.nan, CI_low=np.nan, CI_high=np.nan, p=1.0,
                             note=f"non-estimable: {type(ex).__name__}"))
        # KM 描述: 中位分组
        med = df[f"{g}_z"].median()
        hi_g = df[f"{g}_z"] > med
        a = df[hi_g]; b = df[~hi_g]
        lr = logrank_test(a.OS_time_days, b.OS_time_days, a.OS_event, b.OS_event)
        km_rows.append(dict(cohort=cohort, gene=g, split="median",
                            n_hi=int(hi_g.sum()), ev_hi=int(a.OS_event.sum()),
                            n_lo=int((~hi_g).sum()), ev_lo=int(b.OS_event.sum()),
                            logrank_p=float(lr.p_value)))

cox = pd.DataFrame(rows)
cox["q_BH_9test"] = bh(cox["p"].values)
cox.to_csv(os.path.join(D3, "external_cox_9test.tsv"), sep="\t", index=False)
km = pd.DataFrame(km_rows)
km.to_csv(os.path.join(D3, "external_km_logrank.tsv"), sep="\t", index=False)

# TCGA 对照 (D2 主臂结果)
tcga = {"IGF2BP1": dict(hr=1.25162, p=0.016231, q=0.048693),
        "IGF2BP2": dict(hr=0.90579, p=0.430910, q=0.430910),
        "IGF2BP3": dict(hr=1.00949, p=0.927510, q=0.927510)}
out = json.dumps({
    "nine_test_family": cox.to_dict(orient="records"),
    "BH_family": "9 tests (3 cohorts x 3 genes, M3 continuous per-SD, cohort-specific covariates, Efron)",
    "non_estimable_rule": "p=1 enters BH denominator (locked before fitting)",
    "tcga_main_arm_reference": tcga,
}, indent=1)
json.dump(json.loads(out), open(os.path.join(D3, "external_9test_results.json"), "w", encoding="utf-8"), indent=1)

print(cox.to_string(index=False))
print()
print(km.to_string(index=False))
print()
print("D7+D8 DONE ->", D3)
