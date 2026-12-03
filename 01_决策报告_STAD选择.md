# 决策报告：以 Genes 2026;17:1540 为模板，目标癌种选定 STAD
**2026-12-03 ｜ 报告人：Hermes ｜ 用途：专家审查 + 后续执行依据**

---

## 0. 一页结论

1. **选定胃腺癌（TCGA-STAD）作为 genes-17-01540 式"IGF2BP 家族稳健性审计"的目标癌种**，在 10 个候选癌种中综合排名第一。
2. 立论核心：**IGF2BP1 在胃癌存在已发表的三方方向矛盾**（肿瘤抑制 vs 促癌 vs 促进展+免疫逃逸），加上 IGF2BP3 大体一致的不良方向主张 + 横跨 2015–2026 的 60+ 篇表达-预后文献——审计文体的"待裁案件"已经现成，且**同款审计文体在胃癌为 0 占领**（检索式见 §3.3）。
3. 数据链路已逐条实测闭环：TCGA 临床文件已下载并过官方 MD5；表达矩阵主源确定（1.88GB EB++ 合并矩阵，官方 MD5 背书）；5 个 GEO 外部队列全部确认可下（Content-Length 实测）。
4. 需要专家裁决 7 项（§9），其中最重要的是：表达矩阵源从模板的 OncoLnc 改为 EB++（Xena 匿名通道 2026-12-03 实测已关闭，证据 §4.2）。

---

## 1. 模板是什么（解剖要点）

Genes 2026;17:1540（IGF2BP1/2/3 × LUAD/LUSC，收稿 10-22 → 接收 11-26，**35 天**）。体裁是**稳健性审计**而非发现型文章：检验已发表的家族成员生存关联在"三基因同时进入多因素 + 连续表达敏感性 + 外部队列重估 + 多重检验校正族"下是否还成立。**主体结果阴性仍被接收**（"No primary adjusted median-group gene test met BH q<0.05"是摘要第一层级结论）。完整解剖见 `04_模板解剖/genes-17-01540_审计骨架.md`。

对模板的可复刻性判断：执行链短（Cox+KM+相关+GSEA，无单细胞、无建模包、无云机）；阴性结果本身就是论文（确定性最高）；唯一的真工作量在写作的严谨度与可复现包的沉淀。

---

## 2. 选择思路：五维标准与十癌种筛查

### 2.1 审计文体的五维标准（与签名型模板不同）

| 维度 | 权重 | 说明 |
|---|---|---|
| 审计动机 | 最高 | 该癌种已有多少篇"表达-预后"主张？主张越集中、越依赖单一模型，审计越有靶子 |
| 占领状态 | 高 | 同癌种是否已有审计/再分析型文章（robustness/reanalysis/audit/overfitting 检索） |
| TCGA 臂 | 高 | 主发瘤 RNA-seq 数 + **死亡事件数**（Cox 功效取决于事件而非 N） |
| 外部 GEO 队列 | 高 | 模板核心步骤是外部重估；≥2 个带 OS 的全转录组队列为底线 |
| 期刊适配 | 中 | MDPI Genes 实证收审计体裁（模板本身）+ 纯生信（2026 年 6–11 月 134 命中/4 篇全计算发文） |

### 2.2 十癌种筛查结果（三个并行核查任务，日志在 02_证据_raw/10癌种筛查/）

| 排名 | 癌种 | 主张文献 | 审计占领 | TCGA 肿瘤/死亡 | GEO 外部 OS | 硬伤 |
|---|---|---|---|---|---|---|
| **1** | **STAD** | **66 命中/~25 专注** | **0** | 412/163（40%） | **5 队列 ~1300 例** | 赛道文献多（但审计位空） |
| 2 | HNSCC | 14（IHC 9） | 0 | 520 | 2 队列 367 例 | HPV 混合 |
| 3 | OV | 10（含 BP3 两方矛盾） | 0 | 427/349（82%） | 3 队列 567 例 | 组织学混合 |
| 4 | HCC | 11 | 0 | 371/132 | 3 队列 | — |
| 5 | KIRC | 6（全 IHC，零转录组复检） | 0 | 537 | **弱**（48+32CSS+ProMISe） | 外部臂撑不起模板核心步骤 |
| 6 | BRCA | 10 | 0 | 1094/**152（14%）** | 2+METABRIC | 事件率硬伤 |
| 7 | PDAC | 7 | **中度上升**（Heliyon 2024 ML 再分析已用同款队列） | 178 | 2+1 标签乱 | 新颖性被蚕食 |
| 8 | LUAD/LUSC | — | IGF2BP 被模板本身占 | 1051 | 4 个 | 换家族才可行 |
| ✗ | ESCC | 6 | 0 | SCC 仅 91 | 2（需探针重映射） | TCGA 臂太小 |
| ✗ | COAD/READ | 5+ | 饱和 | 633 | — | 与在手 CRC 稿冲突，排除 |

### 2.3 STAD 胜出的三条决定性理由

1. **冲突主张现成**：IGF2BP1 三方矛盾（§3.4）+ IGF2BP3 有 meta 分析（PMID 28652767）明言跨研究不一致。审计文不用制造冲突，只需裁决冲突。
2. **外部臂全表最肥**：模板用 3 个外部队列；STAD 可用 5 个 ~1300 例（2 个 OS 在元数据、2 个在论文、1 个 SuperSeries 需去重），审稿人无"外部不足"攻击面。
3. **人群异质性从劣势变卖点**：TCGA（西方为主）vs GSE84437（韩国）、GSE15459（新加坡）——既有预印本报告过 TCGA 与 ACRG 的风险方向反转（biorxiv 2025.09.14.676054，Lauren 分层语境），审计文检验跨人群可迁移性恰好把这个"问题"变成研究问题。

---

## 3. STAD 验证过程（六步，全部可复算）

### 3.1 主张文献密度检索（2026-12-03，eutils esearch）

```
("IGF2BP"[tiab] OR "IGF2BP1"[tiab] OR "IGF2BP2"[tiab] OR "IGF2BP3"[tiab] OR "IMP3"[tiab])
AND gastric[tiab] AND (prognos*[tiab] OR survival[tiab])
```
**命中 66 篇**（原始返回：`API返回/claims_search_66命中.json`；60 篇 esummary：`claim_papers_STAD_esummary_66篇.json`；分类表：`claim_papers_STAD_分类表.csv`）。
构成：IGF2BP1 8 篇 / IGF2BP2 8 篇 / IGF2BP3(IMP3) 14 篇 / m6A 调控上下文 30 篇。其中 20 篇明确基于 TCGA/GEPIA/GEO 公共数据（子检索 JSON 同目录）。

### 3.2 关键主张清单（审计靶子）

- **IGF2BP1 三方矛盾**：
  - PMID 38115228（Cancer Sci 2024）：**肿瘤抑制**功能——通过降解 MYC
  - PMID 35489385（Exp Cell Res 2022）：**促癌**——c-Myc 依赖糖酵解加速
  - PMID 37817028（Mol Biotechnol 2024）：**促癌**——加速进展与免疫逃逸
- IGF2BP3 方向一致（不良）：Mol Cancer 2017（TMA IHC，DSS 差，PMID 28399871）、Oncotarget 2017（H19-PEG10/BP3）、meta 分析 PMID 28652767（跨实体瘤，作者自注结果不一致）、Cell Signal 2026（SLC7A11/铁死亡）、Hum Genomics 2025（m6A 低甲基化+BP3 过表达预后）
- IGF2BP2 不良：Cell Signal 2022（HMGA1 EMT）、Cell Signal 2026（CSF2 代谢）、J Transl Med 2024（PD-L1 免疫逃逸）

### 3.3 审计占领检索（0 命中，原始返回已存档）

```
(IGF2BP1/2/3/IMP3[tiab]) AND (gastric OR STAD[tiab])
AND (robustness OR reanalysis OR audit OR confound* OR overfitting)[tiab]
→ count = 0
```
与其他 9 癌种同法检索均为 0——**整个审计文体在 IGF2BP×实体瘤预后领域（肺以外）全部空位**。

### 3.4 TCGA 臂实测（GDC API，2026-12-03）

- Primary Tumor × Gene Expression Quantification：**412 文件**；vital_status 分桶 **alive 249 / dead 163**（事件率 ~40%）。原始 JSON：`API返回/gdc_stad_primary_tumor_412例.json`。
- 口径说明：早前筛查轮的"443"为含其他 sample_type 的 case 计数；**412 = 分析集**（与模板"expression cohort"口径一致）。

### 3.5 外部 GEO 队列（5 个，全部 HEAD 实测 Content-Length）

| 队列 | n | OS 位置 | series matrix 大小 | 平台 |
|---|---|---|---|---|
| GSE84437 | 483 样本（433 患者） | **GSM 元数据内** | 130,863,613 B | Illumina HumanHT-12 |
| GSE15459 | 200 | 论文（新加坡队列） | 42,511,569 B | Affy（同平台组） |
| GSE57303 | 70 | 论文 | 12,892,785 B | Affy U133Plus2 |
| GSE66229 | 400 | 论文 | 113,340,046 B | Agilent |
| GSE62254 (ACRG) | 300 | 论文（Nat Med 2015） | 85,256,104 B | Affy U133Plus2 |
| （补充）GSE29272 | 268（134 配对正常） | 论文（PLoS One 2013） | 27,663,216 B | Affy U133A |

**⚠️ 患者重叠声明（模板规则：重叠必须主动声明）**：GSE66229 与 GSE62254 标题完全相同——GSE66229 是 GSE62254 的 SuperSeries，两者患者重叠，**不得同时作为独立外部验证**。D1 下载后需做患者级去重核对（预期去重后独立外部样本 ~833–1133 例）。

### 3.6 期刊适配（15 刊实测，日志在 MDPI期刊版图/）

Genes：2026-06-01~11-30 窗口 134 命中，最新 15 篇中 4 篇纯公共数据计算文章；生信为常设 section；APC CHF 2600（≈$3137）；PubMed 收稿→接收中位 **29 天**。同一编辑窗口内接收了两篇同体裁模板（genes-17-01555 CRC 单细胞签名 11-30 发；genes-17-01540 本模板 11-28 发）。Cancers 若冲高需满足其明文要求（多数据库验证+签名 benchmark）——本设计天然满足，可作备选。

---

## 4. 数据下载方案（通道已逐条实测）

### 4.1 已完成（证据在 02_证据_raw/）

| 文件 | 大小 | MD5 | 状态 |
|---|---|---|---|
| TCGA-CDR-SupplementalTableS1.xlsx（GDC API 1b5f413e-…） | 2,945,129 B | **a4591b2dcee39591f59e5e25a6ce75fa = 官方一致** | ✅ 已入包 |
| PanCanAtlas 开放清单（含表达矩阵 ID/MD5） | 15 行 | — | ✅ 已入包 |

### 4.2 通道实测记录（冒烟测试，记录在 冒烟测试/）

1. **代理为必需**：直连 NCBI 被 RST（curl http:000），代理 127.0.0.1:21080 稳定（eutils 4.15s 内 3 连发全成功）。全部脚本已内置 `-x http://127.0.0.1:21080 --ssl-no-revoke`（Schannel 版 curl 必须带 revoke 旁路）。
2. **curl -o 在本机不可用**（原生 curl 不认 MSYS 路径 → exit 23 零字节写入），已全部改用 bash 重定向 `>`。
3. **Xena S3 匿名访问已关闭**（tcga-xena-hub 与 toil-xena-hub 均 S3 AccessDenied，含 ListObjects；证据 S3ERR）。模板所用 OncoLnc 首页存活（HTTP 200）但其 STAD 批量下载路径已 404。**故表达矩阵主源改为 EB++ pancanatlas 合并矩阵**（见 4.3），与模板源（OncoLnc RNASeqV2 normalized RSEM）的差异需专家裁决（§9-③）。
4. GDC API / GEO FTP / md5sum 链路全部实测通畅。

### 4.3 待执行下载清单（D1，脚本 03_下载脚本/）

| # | 文件 | 来源 | 大小 | 校验 |
|---|---|---|---|---|
| D1-1 | EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv | GDC API `3586c0da-64d0-4b74-a449-5ff4d9136611` | **1,882,540,959 B (1.88GB)** | md5 02e72c33071307ff6570621480d3c90b；`curl -C -` 断点续传 |
| D1-2 | clinical_PANCAN_patient_with_followup.tsv（吸烟史） | GDC API `0fc78496-818b-4896-bd83-52db1f533c5c` | 18,633,685 B | md5 ffcb35edda305dd8d615497f9214eb92 |
| D1-3~8 | 6 个 GEO series matrix（§3.5 表） | ftp.ncbi.nlm.nih.gov | 共 ~412MB | gunzip 后格式自检 |
| D1-9 | PanCan-General_Open_GDC-Manifest_3.txt | gdc.cancer.gov | 小 | 已在包内 |

按代理实测吞吐（NCBI ~170KB/s 级），D1-1 预计 2.5–3.5 小时（断点续传兜底）；GEO 合计 ~40–70 分钟。

### 4.4 表达值口径说明

EB++ 为 pancan 级 EB 校正后的 normalized RNASeqV2（log2 尺度），非模板的 per-cancer OncoLnc 文件。STAD 列提取后：① 与 TCGA-CDR barcode 前 12 位链接；② IGF2BP1/2/3 值分布与文献方向预检（BP3 上调、BP1 争议——作为管线 sanity，非结局导向）；③ 若 EB++ 异常，备选 = GDC 412 个 STAR gene-counts TSV（4.2MB×412 ≈ 1.7GB，authoritative 但重）。

---

## 5. 审计设计骨架（STAD 版）

1. 主模型：IGF2BP1/2/3 中位分组**同时进入** Cox + 年龄>65/性别/吸烟/分期 III–IV（口径随模板），BH 3 检验族；PFI 为次要终点（TCGA-CDR PFI 字段）。
2. 敏感性：连续 log2(EB++ +1) per SD；restricted cubic splines（固定 10/50/90 分位）检验 BP1"阈值假象"。
3. 亚型敏感性：TCGA 分子亚型（EBV/MSI/GS/CIN）与 Lauren 分层（模板用双组织学，STAD 版以分层敏感性替代）。
4. 外部重估：GSE84437（OS 在元数据）+ GSE15459/57303/66229∩62254（去重后）独立拟合，15+ 检验一族 BH；探针唯一映射（mygene.info scopes=reporter）。
5. 共表达面板：IGF2BP1/2/3 + MYC（BP1 矛盾焦点）+ HER2/FGFR2/CDKN2A/SOX2/TP53 + 年龄，全 36 对 BH。
6. GSEA Hallmark（GSEApy，1000 置换，seed 固定，全部结果进 SI）。
7. HPA 胃癌 IHC 描述性 + 方向验证可选 GSE29272 正常对照（§9-⑤）。
8. 可复现包：脚本+checksums+患者级分析数据随投稿进 SI。

**阴性兜底**：若 3 主检验全阴性，按模板先例仍成文投 Genes——承诺不挑模型、不换 cutoff（预先声明）。

---

## 6. 风险与对策

| 风险 | 等级 | 对策 |
|---|---|---|
| EB++ 1.88GB 经代理中断 | 中 | `curl -C -` 断点续传 + 分段校验；备选 GDC per-file |
| GSE66229/62254 患者重叠未去重被审稿人抓 | 高（若漏） | 模板规则主动声明 + D1 患者级核对（§3.5） |
| 主张文献多为中文/机制文章，TCGA 臂主张少 | 低 | 审计对象是"表达-生存关联"整体，IHC 队列主张同样在列（Mol Cancer 2017 等） |
| STAD 赛道饱和被质疑新颖性 | 中 | 新颖性声明锁定在"审计/稳健性"层（0 占领），Discussion 引模板先例 |
| 方向反转（东西方人群）导致外部全阴性 | 中 | 按模板先例：阴性放摘要、不一致性本身是结论（"incomplete external consistency"） |
| Claude/AI 披露 | 低 | 按模板 §2.8 格式披露 |

---

## 7. 与备选（HNSCC/OV）对比

| | STAD | HNSCC | OV |
|---|---|---|---|
| 冲突主张 | **BP1 三方** | 无 | BP3 两方 |
| 外部队列 | **5 个 ~1300 例** | 2 个 367 例 | 3 个 567 例 |
| 事件率 | 40% | — | 82% |
| 占领 | 0 | 0 | 0 |
| 与用户现有工作冲突 | 无 | 无 | 无 |

HNSCC/OV 保留为备选；若 STAD 被裁决放弃，两包的验证材料可复用（10癌种筛查日志已含全部证据）。

---

## 8. 执行路线图（裁决通过后）

| 日 | 动作 |
|---|---|
| D0 | 跑 03_下载脚本（EB++ 后台断点续传 + GEO 6 文件）；GDC STAD 临床 API 拉取与 CDR 交叉核对 |
| D1 | 患者级去重核对（GSE62254⊂GSE66229）；IGF2BP1/2/3 分布 sanity；探针重映射（mygene） |
| D2–D4 | 主模型 + 连续敏感性 + spline；亚型/Lauren 分层 |
| D5–D6 | 外部 5 队列重估 + 共表达 + GSEA |
| D7–D8 | 全部 SI 表格沉淀（对齐模板格式）；HPA IHC 描述 |
| D9–D13 | 写作（模板骨架逐节对齐；防御语句库直接复用） |
| D14 | 包内自审 + 交 AutoClaw 互证轮 |

---

## 9. 专家裁决清单（7 项）

| # | 待裁决 | 建议默认 |
|---|---|---|
| ① | STAD 终选确认（vs HNSCC/OV） | **STAD** |
| ② | IGF2BP1 三方矛盾是否升为标题级卖点（标题含 conflict/reappraisal 字眼） | 是——审计文的核心卖点 |
| ③ | 表达矩阵源：EB++（1.88GB，log2 pancan 校正）替代模板的 OncoLnc——接受偏差吗？ | 接受（Xena 匿名已关闭，OncoLnc 批量路径 404，证据 §4.2） |
| ④ | 外部队列：5 个全用 vs 核心 3 个（84437/15459/62254） | 全用（去重后）——外部臂是本设计对模板的增量 |
| ⑤ | 是否加 GSE29272（134 配对正常）做表达方向验证 | 加——低成本、补方向证据 |
| ⑥ | 临床协变量口径（模板 4 项照搬 vs 加 Lauren/亚型交互项） | 主模型照搬模板（3 基因+4 协变量），分层只做敏感性——不违背模板的"不挑模型"承诺 |
| ⑦ | 阴性兜底承诺（主检验全阴性仍投 Genes） | 承诺并写入预注册式声明 |

---

## 10. 附录：证据文件索引

| 声称 | 证据文件 |
|---|---|
| 主张 66 篇 | API返回/claims_search_66命中.json + claim_papers_STAD_分类表.csv |
| 审计 0 占领 | API返回/audit_occupancy_STAD_0命中.json |
| TCGA 412/163 | API返回/gdc_stad_primary_tumor_412例.json |
| 5 队列可得 | API返回/geo_externals_5队列_esummary.json + 冒烟测试/ |
| CDR 完整性 | 已下载数据/TCGA-CDR-…xlsx（md5 官方一致） |
| 十癌种筛查 | 10癌种筛查/task0-2.log |
| 期刊实证 | MDPI期刊版图/task0-3.log |
