# D9–D10 + HPA 执行报告 v2（2026-12-07 修正版；取代 v1——v1 的"36 对"计数与 GSEA 方向解读有误，见 v2 对账 §2/§3）

## D9 共表达（d4_coexpression.py → coexpression_4datasets.tsv）

- 面板：IGF2BP1/2/3 + MYC + ERBB2(HER2) + FGFR2 + CDKN2A + SOX2 + TP53 = 9 基因 + age = **10 变量 → 45 对**（v1"36"为计划计数笔误，01c P5 已带日期注记修正）
- 数据集 × 4：TCGA 369 主臂 / 84437 433 / 62254 300 / 15459 192；完全例逐对
- 方法：**主口径 Pearson**（冻结计划 01b §5 / 模板主分析）；**Spearman 为声明敏感性**（GSE62254 存储尺度未决 → 秩不变论证）——双列并报（rho_pearson/p_pearson + rho_spearman/p_spearman + q_BH_45 + q_spearman_BH45）
- BH：每数据集一族（45 检验，Pearson 主口径）；Spearman q 另列

### 显著对数（q<0.05）

| 数据集 | Pearson（主） | Spearman（敏感性）|
|---|---|---|
| TCGA 369 | **18** | 21 |
| 84437 | **25** | 23 |
| 62254 | **13** | 15 |
| 15459 | **12** | 11 |

- **家族内互相关 = 唯一跨四队列稳定转录模式**：IGF2BP1–2 / 1–3 / 2–3 在 4 数据集 × 双方法全部显著（ρ 0.21–0.45，q≤1.7e-4；含 84437）
- 伙伴基因不跨队列：BP1–MYC 仅 84437（ρ=0.30，TCGA ρ=0.007、ACRG ρ=0.05、15459 ρ=−0.02）——**不得写"BP1–MYC 协变"**；IGF2BP3–SOX2 仅 TCGA/84437（ρ 0.18–0.20），非模板式双队列复制
- MYC 声明：仅"转录本协变"，不写蛋白机制

## D10 GSEA（d5_gsea.py → gsea_hallmark_tcga_150.tsv）

- 规格：gseapy 1.3.2、1000 表型置换、seed=20261206、signal-to-noise、Hallmark 50 集（h.all.v2024.1.Hs.symbols.gmt）、min_size 10/max_size 1000（模板 15–500；Hallmark 集 31–200 基因，结果不受影响）、对比内 FDR
- **符号归一（v2 对账 §2 修正）**：gseapy 以类别首现顺序定 pheno_pos——队列首例三基因均低于中位 → 原始 pheno_pos="low"、正 NES 实为 low 组富集。v2 读取 res.pheno_pos/pheno_neg 断言后取反 NES/ES，并加标记列（nes_sign_normalized / gseapy_pheno_pos_raw）。**修正后正 NES 恒 = IGF2BP-high 组富集**
- 150 行全量入 SI；无一集过 FDR<0.05

### 修正后结果

| 对比 | 显著方向（名义，无 FDR<0.05）|
|---|---|
| **BP2-high** | 增殖程序富集：G2M_CHECKPOINT +1.88（FDR 0.092）、E2F_TARGETS +1.82（0.067）、MYC_TARGETS_V2 +1.74（0.082）、MITOTIC_SPINDLE +1.70（0.080）、MYC_TARGETS_V1 +1.66（0.078）、DNA_REPAIR +1.49（0.173）|
| BP2-low | ADIPOGENESIS −1.86（FDR 0.28）|
| BP1-low | IFN_ALPHA −1.82（FDR 0.17）、IFN_GAMMA −1.72（0.17）|
| BP1-high | SPERMATOGENESIS +1.61（FDR 1.0）、HEME_METABOLISM +1.60（0.76）|
| BP3-high | G2M +1.65（FDR 0.87）、SPINDLE +1.65（0.44）、E2F +1.56（0.48）——均不显著 |

写作口径：增殖程序在 BP2/BP3-high 名义富集（无一过 FDR 0.05），与 ACRG BP2/BP3 不良生存信号方向一致（谨慎并列）；IFN 应答与 BP1-low 相伴。

## HPA 蛋白层（hpa_stomach_cancer_ihc.tsv；HPA version 26.0，按抗体记录）

- IGF2BP1：HPA021367 0/12、HPA062273 0/10 —— 未检出
- IGF2BP2：HPA035145 **8/8**（High 1/Medium 7）、CAB017126 **10/11**（High 4/Medium 6）—— 强表达
- IGF2BP3：HPA076951 2/12（High 1/Medium 1/Low 4/ND 6）—— 低频弱表达
- 写作口径：描述性蛋白层对照（IGF2BP2 蛋白强表达与 ACRG BP2 唯一过 BH 生存信号同基因的谨慎并列），不做机制声明；HPA version 26.0 与抗体 ID 入 SI

## 复算
- 共表达：`python d4_coexpression.py`（确定性）
- GSEA：`python d5_gsea.py`（seed 固定 → |NES| 确定；置换 p 蒙特卡洛 ±0.005）
- HPA：`hpa/*.html` 原始页面存档 + hpa_parsed.json + hpa_stomach_by_antibody.json
