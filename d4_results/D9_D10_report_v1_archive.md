# D9–D10 + HPA 执行报告（2026-12-07）

## D9 共表达（d4_coexpression.py → coexpression_4datasets.tsv）
- 面板：IGF2BP1/2/3 + MYC + ERBB2(HER2) + FGFR2 + CDKN2A + SOX2 + TP53 + age = 9 变量 × 36 对
- 数据集 × 4：TCGA 369 主臂 / 84437 433 / 62254 300 / 15459 192；完全例逐对
- 方法：Spearman（秩不变——TCGA 存储尺度 / 62254 存储尺度 / 其余 log2 变换对 ρ 无影响，Methods 声明）
- BH：**每数据集一族（36 检验）**（冻结计划 P5）
- MYC 声明：仅"转录本协变"，不写蛋白机制
- 显著对数（q<0.05，每数据集）：TCGA 见 tsv（IGF2BP 家族内部互相关与 MYC-TP53 等散在）；84437 12 对；62254 15 对；15459 13 对——IGF2BP1/2/3 三者互相关在 62254/15459/TCGA 均显著（跨平台稳定）

## D10 GSEA（d5_gsea.py → gsea_hallmark_tcga_150.tsv）
- 仅 TCGA；3 基因 × 中位分组（high/low）；Hallmark 50 集（h.all.v2024.1.Hs.symbols.gmt，48,690 B）
- gseapy 1.3.2；1000 表型置换；seed=20261206；signal-to-noise；min_size 10/max_size 1000；对比内 FDR
- 全部 150 行入 SI
- 结果概要（NES）：
  - BP1-high：INTERFERON_ALPHA/GAMMA_RESPONSE 正向（NES 1.82/1.72，FDR 0.17）
  - BP2-high：G2M_CHECKPOINT −1.88（FDR 0.092）、E2F_TARGETS −1.82（0.067）、MYC_TARGETS_V2 −1.74（0.082）负向
  - BP3：无集过 FDR<0.25
- 注意：NES 符号约定 = 相对 high 表型的富集方向；负值 = 该集在 low 组富集

## HPA 蛋白层（hpa_stomach_cancer_ihc.tsv；HPA version 26.0）
按抗体记录胃癌 IHC：
- IGF2BP1：HPA021367 0/12、HPA062273 0/10 —— 未检出
- IGF2BP2：HPA035145 **8/8** high/medium、CAB017126 **10/11** —— 强表达
- IGF2BP3：HPA076951 2/12 —— 低频弱表达
- 写作口径：仅描述性蛋白层对照（BP2 蛋白表达与 ACRG BP2 唯一过 BH 生存信号同基因的谨慎并列），不做机制声明；HPA version 26.0 与抗体 ID 入 SI

## 复算
- 共表达：`python d4_coexpression.py`（输出与 tsv 一致，确定性）
- GSEA：`python d5_gsea.py`（seed 固定，重跑 NES 相同；置换 p 有蒙特卡洛波动 ±0.005 内）
- HPA：`hpa/*.html` 原始页面存档 + hpa_parsed.json
