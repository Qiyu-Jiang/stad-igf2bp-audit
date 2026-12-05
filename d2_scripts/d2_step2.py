# D2 Step2: RCS 两族（非线性 1df + 总体关联 2df）+ Lauren 交互族（LR ×3）
import os, json
import pandas as pd
import numpy as np
from lifelines import CoxPHFitter

DATA = r"C:\Users\Administrator\stad_audit_data"
D1 = os.path.join(DATA, "d1")
D2 = os.path.join(DATA, "d2")
IGF = ["IGF2BP1", "IGF2BP2", "IGF2BP3"]
COVS = ["age_gt65", "gender", "stage_III_IV"]

cc = pd.read_csv(os.path.join(D1, "tcga_analysis_cohort_lauren.tsv"), sep="\t")
for c in COVS + ["OS_event"]:
    cc[c] = cc[c].astype(float)
cc["OS_time_days"] = pd.to_numeric(cc["OS_time_days"], errors="coerce")
for g in IGF:
    z = (cc[f"{g}_expr"] - cc[f"{g}_expr"].mean()) / cc[f"{g}_expr"].std(ddof=1)
    cc[f"{g}_z"] = z
cuts = json.load(open(os.path.join(D2, "cutoffs.json"), encoding="utf-8"))
for g in IGF:
    cc[f"{g}_med"] = (cc[f"{g}_expr"] > cuts[g]["median"]).astype(float)   # 与主臂同一截点（cutoffs.json）

def bh(pvals):
    p = np.asarray(pvals, float); n = len(p)
    o = np.argsort(p); r = p[o] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(r[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(q, 1.0)
    return out

def rcs_basis(x, knots):
    """Harrell 3 结 RCS（冻结审查 §2-1 修正口径）：返回 (x, N1)。
    N1 = t1 - ((k3-k1)/(k3-k2))*t2 + ((k2-k1)/(k3-k2))*t3，
    t1/t2/t3 = max(x-k,0)^3；模型 = x + N1（非线性 1 df），
    总体关联 = [x,N1] vs 去基因（2 df）。"""
    k1, k2, k3 = knots
    t1 = np.maximum(x - k1, 0) ** 3
    t2 = np.maximum(x - k2, 0) ** 3
    t3 = np.maximum(x - k3, 0) ** 3
    N1 = t1 - ((k3 - k1) / (k3 - k2)) * t2 + ((k2 - k1) / (k3 - k2)) * t3
    return x, N1

rows = []
for g in IGF:
    knots = np.percentile(cc[f"{g}_z"], [10, 50, 90])
    gx, N1 = rcs_basis(cc[f"{g}_z"].values, knots)
    d = cc[[f"{h}_z" for h in IGF if h != g] + COVS + ["OS_time_days", "OS_event"]].copy()
    d[f"{g}_lin"] = gx
    d[f"{g}_N1"] = N1
    d = d.dropna()
    others = [f"{h}_z" for h in IGF if h != g]
    # 模型A：线性（该基因线性项 + 另两基因线性 + 协变量）
    mA = CoxPHFitter().fit(d[["OS_time_days", "OS_event"] + [f"{g}_lin"] + others + COVS],
                           duration_col="OS_time_days", event_col="OS_event")
    # 模型B：Harrell RCS = x + N1（非线性 1 df = B vs A）
    mB = CoxPHFitter().fit(d[["OS_time_days", "OS_event"] + [f"{g}_lin", f"{g}_N1"] + others + COVS],
                           duration_col="OS_time_days", event_col="OS_event")
    # 模型C：去该基因（总体关联 2 df = B vs C 的 2 df 差）
    mC = CoxPHFitter().fit(d[["OS_time_days", "OS_event"] + others + COVS],
                           duration_col="OS_time_days", event_col="OS_event")
    lr_nonlin = 2 * (mB.log_likelihood_ - mA.log_likelihood_)          # 1 df
    lr_overall = 2 * (mB.log_likelihood_ - mC.log_likelihood_)         # 2 df
    from scipy.stats import chi2 as _c2
    p_nonlin = float(_c2.sf(lr_nonlin, 1)); p_overall = float(_c2.sf(lr_overall, 2))
    rows.append(dict(family="RCS_nonlinear", gene=g, stat=lr_nonlin, df=1, p=p_nonlin, n=len(d)))
    rows.append(dict(family="RCS_overall", gene=g, stat=lr_overall, df=2, p=p_overall, n=len(d)))

fin = rows   # 6 行，按 gene 交错（nonlin, overall ×3）——BH 按 family 分族（v2 对账 §2-2 修正）
p_non = [r["p"] for r in fin if r["family"] == "RCS_nonlinear"]
p_ov = [r["p"] for r in fin if r["family"] == "RCS_overall"]
q_non, q_ov = bh(p_non), bh(p_ov)
i = j = 0
for r_ in fin:
    if r_["family"] == "RCS_nonlinear":
        r_["q"] = float(q_non[i]); i += 1
    else:
        r_["q"] = float(q_ov[j]); j += 1

# ---- Lauren 交互族（Int+Diff 子集，LR ×3，BH）----
dL = cc[cc["Lauren"].isin(["Intestinal", "Diffuse"])].copy()
dL["Lauren_bin"] = (dL["Lauren"] == "Diffuse").astype(float)
dL["lauren_cov"] = dL["Lauren_bin"]
base_covs = COVS + ["lauren_cov"]
def fit_LR(full_df, full_covs, red_df, red_covs):
    cf = CoxPHFitter().fit(full_df[["OS_time_days", "OS_event"] + full_covs],
                           duration_col="OS_time_days", event_col="OS_event")
    cr = CoxPHFitter().fit(red_df[["OS_time_days", "OS_event"] + red_covs],
                           duration_col="OS_time_days", event_col="OS_event")
    return 2 * (cf.log_likelihood_ - cr.log_likelihood_), len(full_df), int(full_df["OS_event"].sum())

inter_rows = []
dI = dL.copy()
for g in IGF:
    dI[f"{g}_xL"] = dI[f"{g}_med"] * dI["Lauren_bin"]
full_covs = [f"{g}_med" for g in IGF] + ["Lauren_bin"] + [f"{g}_xL" for g in IGF] + COVS
red_covs = [f"{g}_med" for g in IGF] + ["Lauren_bin"] + COVS
stat, n_i, ev_i = fit_LR(dI, full_covs, dI, red_covs)
# 分基因交互：整族 LR 是 3 df；逐基因 1 df LR = 去掉单个交互项
p_list = []
for g in IGF:
    drop = f"{g}_xL"
    red_g = [c for c in full_covs if c != drop]
    st, _, _ = fit_LR(dI, full_covs, dI, red_g)
    p = float(_c2.sf(st, 1))
    p_list.append(p)
    inter_rows.append(dict(family="Lauren_interaction", gene=g, stat_lr=st, df=1, p=p, n=n_i, events=ev_i))
q_i = bh(p_list)
for r_, q in zip(inter_rows, q_i):
    r_["q"] = q

pd.DataFrame(fin).to_csv(os.path.join(D2, "rcs_results.tsv"), sep="\t", index=False)
pd.DataFrame(inter_rows).to_csv(os.path.join(D2, "lauren_interaction_results.tsv"), sep="\t", index=False)
print(json.dumps({
    "RCS": [{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()} for r in fin],
    "Lauren_interaction": [{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()} for r in inter_rows],
    "Lauren_subset": {"n": n_i, "events": ev_i},
}, ensure_ascii=False, indent=1))
