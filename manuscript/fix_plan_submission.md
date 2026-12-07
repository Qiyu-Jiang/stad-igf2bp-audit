# 投稿包修复方案（据 STAD_Genes投稿包审查 2026-12-07）— 2026-12-07

原则：不动任何冻结数字；全部为格式/编辑/元数据层修复。关键事实已 eutils 直查定谳（见 §0）。

## §0 关键事实核验（本方案前提）

ACRG 论文 PMIDs eutils esummary 直查（NCBI 直连）：
- **PMID 25894828** = "Molecular analysis of gastric cancer identifies subtypes associated with distinct clinical outcomes" | Nat Med 2015 | **第一作者 Cristescu R**（34 作者，Lee J 第二）——审查人的新标题正确，但其"PubMed 页面 Lee J 列首"提示可排除（eutils authors[0] = Cristescu R）
- **PMID 26121728** = Indian Pediatr 腮腺炎论文——我方工作清单原引全错（错 PMID + 旧标题），采纳审查人修正

→ 引用 9 终版：Cristescu R, Lee J, Nebozhyn M, et al. Molecular analysis of gastric cancer identifies subtypes associated with distinct clinical outcomes. Nat. Med. 2018→**2015**, 21, 449–456. PMID 25894828, DOI 10.1038/nm.3850。

## P0-1 参考文献（39 条全部实化）
- 采纳交付文件 `references_complete_for_submission.md` 全部 39 条（作者前 10 + et al.、期刊缩写、年卷页、DOI）
- 修正点：#9 按 §0 核验版（去"to be confirmed"注记、补 Cristescu 第一作者）；#21 Adv. Sci 卷号/页码格式按 DOI 修正（"https://doi.org/pii: e77677. 10.1002/advs.77677" → 10.1002/advs.202677677 核实后定）
- docx 渲染升级：期刊斜体、年份粗体、卷斜体（builder 增加引用行格式解析）
- 抽 3 条回 PubMed 复核（#8 Yang、#29 Oncotarget、#36 Research）
- 引用编号与正文 [1]–[39] 不变

## P0-2 主稿起草残留清除
- 删两行起草笔记（Target journal 行 + Preregistration commit 链行）——预注册信息只留 §2.11 与 Data Availability
- Markdown 残留：20 反引号（`TCGA.STAD.sampleMap/HiSeqV2`、`-01`、`[III]`、`[EXCLUDED]`、`nes_sign_normalized`、`02a`）→ 纯文本或斜体；*prognostic inference* → Word 斜体；Table 1 注中文路径 → "in the public repository"
- builder 增加斜体段解析（*...*）

## P0-3 SI Table S1 修复
- 源头修：S1 生成器把 "IGF2BP3|IMP3" → "IGF2BP3 (IMP3)"（竖线切列根因）；表头中→英（Year/Journal/Family member/Direction annotation/Title）；"m6A/其他上下文" ×30 → "m6A/other context"；Source 行去中文路径
- S12 列名改可读："gseapy_pheno_pos_raw" → "gseapy phenotype label (raw)"、"nes_sign_normalized" → "NES sign normalized"
- S6c 标题去 "###" 井号
- 重跑 SI docx 构建 → 结构断言（S1 恢复 6 列）

## P0-4 作者信息与声明
- 作者/单位/ORCID/CRediT/Funding/Acknowledgments：保留占位（作者侧）
- **AI 披露如实改写**（审查人文本）："During the preparation of this work, the authors used Hermes Agent (Nous Research; GLM model) for analysis-code generation, statistical re-verification, manuscript drafting and editing. All analyses followed a preregistered plan; the authors reviewed and verified all outputs and take full responsibility for the content."（工具名/版本留作者定稿）
- §2.11 标题 → "Preregistration, plan amendments and use of generative AI"

## P1-1 TIFF 物理尺寸 = 17.1 cm
- d10 打包前处理：DPI 元数据 = 像素宽 ÷ 6.732 in（Fig1 ≈ 381dpi、Fig2 265→重算、Fig3 294、Fig4 ≈409、Fig5 ≈476），使默认物理宽 17.1cm
- PNG 同步设 dpi 元数据
- 17.1cm 下目检 Figure 5 标签可读性；不可读则正文图改"仅 FDR<0.25 集全名 + 其余汇总行"，150 行细节留 SI（届时 d7 改图重出）

## P1-2 Figure 1 盒边（二次修正）
- Main arm 框：高 0.15 → 0.17 且第三行行距收紧（或字号 7.5→7）
- GSE84437 框：宽 0.31 → 0.33 且字号 7.5 → 7.2
- 重出 + 目检验收

## P1-3 Table 1 引用风格统一（全部引用编号）
- "m6A/other context" 行 4 篇（31378454、30946937、32123162、31682716）+ 26115082 编入参考文献 [40]–[44]（从 ESummary 生成完整条目）
- 表头不变（"Representative claims"）；各行全部用 [n]；脚注同步
- 引用完整性断言更新（cited set == 1..44）

## P1-4 Cover letter 事实修正
- "the preregistered IGF2BP family robustness audit … (Genes 2026;17:1540)" → "the robustness audit … (Genes 2026;17:1540)"（该文外部扩展未预注册，不可作 preregistered 修饰）
- Intro 对模板的描述同步自查（现文 "robustness audit in lung adenocarcinoma [2]" 成立，保留）

## 执行顺序
1. 引用文件终版化（39+5 条、#9/#21 核正）→ builder 斜体/粗体解析
2. 稿件残留清除 + Table 1 统一 + AI 披露/§2.11 标题 → 重建主稿 docx
3. S1 生成器修 + S12 列名 → 重建 SI docx
4. TIFF/PNG DPI 重设 + Fig1 盒边修正 → 重出图 → 重嵌 docx
5. Cover letter 修正
6. 验证门：引用 1..44 完整、反引号/星号/中文残留 0、S1 六列、docx_validate、TIFF dpi=17.1cm、目检
7. 重打包 → 交复审

预估工作量与上轮相当（1 个执行轮次）。
