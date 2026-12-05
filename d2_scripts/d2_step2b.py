# D2 Step2b: Lauren 联合 3 df 检验（补存 SI 数字）
import os, json
import pandas as pd
import numpy as np
from lifelines import CoxPHFitter
from scipy.stats import chi2 as _c2

DATA = r"C:\Users\Administrator\stad_audit_data"
D1 = os.path.join(DATA, "d1")
D2 = os.path.join(DATA, "d2")
IGF = ["IGF2BP1", "IGF2BP2", "IGF2BP3"]
COVS = ["age_gt65", "gender", "stage_III_IV"]

cc = pd.read_csv(os.path.join(D1, "tcga_analysis_cohort_lauren.tsv"), sep="\t")
for c in COVS + ["OS_event"]:
    cc[c] = cc[c].astype(float)
cc["OS_time_days"] = pd.to_numeric(cc["OS_time_days"], errors="coerce")
cuts = json.load(open(os.path.join(D2, "cutoffs.json"), encoding="utf-8"))
for g in IGF:
    cc[f"{g}_med"] = (cc[f"{g}_expr"] > cuts[g]["median"]).astype(float)

dL = cc[cc["Lauren"].isin(["Intestinal", "Diffuse"])].copy()
dL["Lauren_bin"] = (dL["Lauren"] == "Diffuse").astype(float)
for g in IGF:
    dL[f"{g}_xL"] = dL[f"{g}_med"] * dL["Lauren_bin"]
full_covs = [f"{g}_med" for g in IGF] + ["Lauren_bin"] + [f"{g}_xL" for g in IGF] + COVS
red_covs = [f"{g}_med" for g in IGF] + ["Lauren_bin"] + COVS
cf = CoxPHFitter().fit(dL[["OS_time_days", "OS_event"] + full_covs], duration_col="OS_time_days", event_col="OS_event")
cr = CoxPHFitter().fit(dL[["OS_time_days", "OS_event"] + red_covs], duration_col="OS_time_days", event_col="OS_event")
stat = 2 * (cf.log_likelihood_ - cr.log_likelihood_)
p = float(_c2.sf(stat, 3))
out = dict(joint_LR_3df=stat, p=p, n=len(dL), events=int(dL["OS_event"].sum()),
           form="三交互项全模型 vs 去全部交互（1 df 逐基因形式见 lauren_interaction_results.tsv）")
json.dump(out, open(os.path.join(D2, "lauren_interaction_joint.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
