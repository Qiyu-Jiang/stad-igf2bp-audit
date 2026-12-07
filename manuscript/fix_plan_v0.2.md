# 修复方案 v0.2（对应成稿 v0.1 审查：P1×7 + P2×11）— 2026-12-07

原则：全部改动落脚本/文本层，不改任何已冻结数字；P1-5 为**冻结计划内**的预设分析补跑（非新增分析）。

## P1 必改

### P1-1 摘要重写 298 → ≤200 词
采纳审查人保留清单（问题/主检验全阴/连续 BP1 未复制/外部 1/9/方向与家族内协变/结论），删身份审计、RCS、GSEA 细节；"all q ≥ 0.30"→"all q ≥ 0.29"；"nine joint three-gene models"→"three non-overlapping cohorts (nine gene tests)"。**新摘要草稿已按 ~200 词拟好，执行时以词数校验落稿。** 两处措辞同步修：IGF2BP1 q=0.049 改 "passed the prespecified BH family at the boundary"；"only family member with consistently detectable (high/medium) protein"。

### P1-2 台账口径统一（四处）
预计算（标题规则 + 审查人点名改向）：**IGF2BP1 机制研究 8 篇 = 7 促（35489385、38029830、37817028、40188301、42881250、42725716、41782876）+ 1 抑（38115228）**；IGF2BP2 方向性主张 6 篇（26115082、36358799、35306138、39080693、40469197、39549859）；IGF2BP3 6 篇（29088808、28399871、32266868、39397122、41803983、41352745）。
- Intro：改为审查人给定句式（"...eight IGF2BP1 mechanism studies carrying an explicit directional claim, seven pro / one anti; IGF2BP2 and IGF2BP3 claims were uniformly pro-oncogenic (n = 6 and 6, row-level verification in Table S1)"）
- Table 1：IGF2BP1 行 "7 pro / 1 anti"；BP2/BP3 行填 6/6；总计行 "IGF2BP1 7/1, IGF2BP2 6 pro, IGF2BP3 6 pro"
- S1 逐行：35489385、37817028、40188301 → pro-oncogenic；全 60 行按同一规则复核一遍（行级核验 = 终稿门槛）
- references #14：只列 IGF2BP1 的 8 篇
注：26115082 为药物基因组学-方向性（非机制实验），行级核验时决定计入方向性主张（保守则 BP2 n=5）。

### P1-3 参考文献两处
- TCGA 2014 → **PMID 25079317**（Cancer Genome Atlas Research Network, Nature 2014;513:202–209）
- GSE84437 → 第一作者 **Yang HK**，Lancet Oncol **2018;19(5):629–638**；29567071/32293340 改标 "GEO-linked PubMed IDs"（不作 cohort citation）
- 终稿前其余逐条过 PubMed（列入投稿清单）

### P1-4 HPA 三处 + 摘要
按审查人 patch 文本改 §3.9（IGF2BP1 0/12、0/10 无 high/medium，low 2/12 如实；"only family member with **consistently detectable (high/medium)** protein"）；Abstract 与 Discussion 同步。

### P1-5 扩展模型（+Lauren +部位）——**执行选项 (a) 补跑**
数据可得性已核实：CDR `icd_o_3_site` 对 369 例 **100% 填充**（C16.0 87 / C16.1 48 / C16.2 88 / C16.3 134 / C16.9 11 / C16.5 1）→ 与 v1.2.1 吸烟情形不同，无豁免理由。
- 规格（冻结计划 P3/P5 原口径）：分析集 = Lauren 标注 234 例（71 事件）；模型 = M2e（中位分割联合）与 M3e（连续 per-SD 联合），协变量 = age_gt65/sex/stage_III_IV + Lauren(Int/Diff/Mixed) + 部位 4 级（Cardia C16.0 | Fundus-Body C16.1-2 | Antrum-Distal C16.3-5 | NOS/Other C16.9+）；每表征 3 基因检验，BH 族内校正
- 落地：新脚本 `d9_expanded_model.py` → 结果 tsv 入仓；SI 新节 **S20**；Results §3.4 后新增一段；§2.11 修订记录第三条（"expanded model executed upon confirming site-field availability in the CDR; dated"）；§2.9 族表加该族
- 输出无论阴阳性均如实入 SI；正文只引用族内判定

### P1-6 §2.7 模板描述更正
改 "differs from the template in gseapy version (1.3.2 vs 1.3.1), size filters (10–1000 vs 15–500; all Hallmark sets 31–200 genes, unaffected) and Hallmark release (2024.1 vs 2026.1)"；删除 "original GenePattern GSEA" 表述。

### P1-7 过线/名义用语
- Abstract、§3.2、Conclusions (ii)：q=0.049 处改 "passed the prespecified BH family at the boundary (q = 0.049)"（RCS 处 "nominal only, q=0.139" 用法正确保留）
- Conclusions (iii)：改 "the only BH-passing external association involved a different family member (IGF2BP2 in ACRG, q = 0.040) and was not observed in TCGA or GSE15459"
- Discussion：confounded → "are sensitive to whether correlated family members are included (conditional estimation)"

## P2 建议（全部采纳，一次性改完）
1. §2.2 "two-knot…3 knots" → "three-knot RCS (Harrell basis; one non-linear term)"
2. §2.1 "log2(scale)" → "log2(normalized count + 1)"
3. §2.5 → "was set before the cross-platform comparison"
4. §2.9/§2.11 加注：身份审计、32 对方向、单基因敏感性、零时生存敏感性 = post-review descriptive additions，不入任何预设族
5. §3.7 删 "including GSE84437, which … audit report had omitted"；BP1–MYC 与 BP3–SOX2 数字改 Pearson 主口径（0.01/0.06/0.03；0.15–0.18）或注明 Spearman——**改用 Pearson 主口径**（与 Table 4 一致）
6. §2.1 "S8a" → "S2"
7. Figure 1 黄框改 "284/412 labeled; 234/369 = 63.4% in analysis cohort"（重出图）
8. Figure 2 标题改 "unadjusted KM (OS: prespecified family; PFI: descriptive)"（重出图）
9. Figure 4 图注改 "Pearson; Spearman in Table S13"（稿件图注改）
10. 标题 "Independent Cohorts" → "**Three Non-Overlapping Cohorts**"（选改名，更准确）
11. 台账删 external_km_logrank.tsv（与 descriptive 重复）；SI 合卷 S15 移至 S14 之后

## 执行顺序与预估
1. d9_expanded_model.py 补跑（P1-5）+ 断言 → S20
2. d7_figures.py 更新（Fig1 黄框、Fig2 标题）重出 → v2 图
3. 稿件文本批改（P1-1/2/3/4/6/7 + P2 全部）→ **v0.2**
4. S1 逐行复核（60 行规则统一）→ S1 终稿
5. SI 重组稿（S15 调序 + S20）+ 重打包（删重复件）→ 交 v0.2 复审
