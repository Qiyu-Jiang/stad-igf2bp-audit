# D10: GSEA — 仅 TCGA，3 基因 x 中位分组，Hallmark 50 集，1000 表型置换，对比内 FDR
# 输入 = Xena HiSeqV2 存储尺度（与模板 GSEA 源同口径，Methods 声明）；全部 150 行入 SI
import os, json
import pandas as pd
import numpy as np
import gseapy

DATA = r"C:\Users\Administrator\stad_audit_data"
D1 = os.path.join(DATA, "d1")
D5 = os.path.join(DATA, "d5")
os.makedirs(D5, exist_ok=True)
GMT = os.path.join(DATA, "h.all.v2024.1.Hs.symbols.gmt")
IGF = ["IGF2BP1", "IGF2BP2", "IGF2BP3"]

# 表达矩阵：Xena 全基因，主臂 369 例
xn = pd.read_csv(os.path.join(DATA, "TCGA_STAD_HiSeqV2_xena.txt.txt"), sep="\t", index_col=0)
xn.columns = [c.strip() for c in xn.columns]
lauren = pd.read_csv(os.path.join(D1, "tcga_analysis_cohort_lauren.tsv"), sep="\t")
samples = [s for s in lauren["sample"] if s in set(xn.columns)]
expr = xn[samples].astype(float)
print(f"GSEA input: {expr.shape[0]} genes x {expr.shape[1]} samples")

# Hallmark 集合
sets = {}
with open(GMT, encoding="utf-8") as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        sets[parts[0]] = [g for g in parts[2:] if g]
print(f"Hallmark sets: {len(sets)}")

all_res = []
for g in IGF:
    med = expr.loc[g, samples].median()
    cls = ["high" if v > med else "low" for v in expr.loc[g, samples]]
    n_hi, n_lo = cls.count("high"), cls.count("low")
    res = gseapy.gsea(data=expr, gene_sets=sets, cls=cls,
                      outdir=None, permutation_num=1000,
                      min_size=10, max_size=1000,
                      weight_method="signal_to_noise", threads=4, seed=20261206, verbose=False)
    r = res.res2d.copy()
    # v2 对账 §2 修正：gseapy 以类别首次出现顺序定 pheno_pos（队列首个样本三基因均低于中位 ->
    # pheno_pos="low"），正 NES 实为 low 组富集。统一归一：若 pheno_pos=="low"，NES/ES 取反，
    # 使正 NES 恒 = high 组富集；并断言 pheno_pos/neg 与 n_high/n_low。
    pp, pn = res.pheno_pos, res.pheno_neg
    assert n_hi + n_lo == len(samples), "phenotype split size mismatch"
    flipped = False
    if pp == "low":
        assert pn == "high", f"unexpected pheno_neg={pn}"
        r["NES"] = -r["NES"].astype(float)
        r["ES"] = -r["ES"].astype(float)
        flipped = True
    assert (pp, pn) in (("high", "low"), ("low", "high"))
    r.insert(0, "comparison", f"{g}_high_vs_low")
    r.insert(1, "gene", g)
    r.insert(2, "n_high", n_hi)
    r.insert(3, "n_low", n_lo)
    r.insert(4, "gseapy_pheno_pos_raw", pp)
    r.insert(5, "nes_sign_normalized", "yes" if flipped else "no")
    all_res.append(r)
    print(f"{g}: {len(r)} sets | pheno_pos_raw={pp} | flipped={flipped} | NES range {r.NES.astype(float).min():.2f}..{r.NES.astype(float).max():.2f}")

gsea = pd.concat(all_res, ignore_index=True)
gsea.to_csv(os.path.join(D5, "gsea_hallmark_tcga_150.tsv"), sep="\t", index=False)

sig = gsea[gsea["FDR q-val"].astype(float) < 0.25]
print(f"total rows: {len(gsea)} | FDR<0.25: {len(sig)}")
print(sig[["comparison", "Term", "NES", "NOM p-val", "FDR q-val", "nes_sign_normalized"]].to_string(index=False))
json.dump({"spec": "GSEA (gseapy 1.3.2), phenotype permutation x1000, seed 20261206, signal-to-noise, Hallmark 50 sets (h.all.v2024.1.Hs), min_size 10/max_size 1000",
           "input": "TCGA Xena HiSeqV2 stored log2 scale, 369 analysis-cohort samples (same as main arm)",
           "sign_convention": "after normalization, positive NES = enriched in IGF2BP-high group (gseapy pheno_pos raw label recorded per row in nes_sign_normalized/gseapy_pheno_pos_raw)",
           "comparisons": {g: "median split high vs low" for g in IGF},
           "fdr": "within-comparison (per frozen plan P5); all 150 rows to SI",
           "n_total": len(gsea)},
          open(os.path.join(D5, "gsea_spec.json"), "w", encoding="utf-8"), indent=1)
print("D10 DONE ->", D5)
