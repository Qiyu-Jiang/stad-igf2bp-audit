# -*- coding: utf-8 -*-
"""Resolve [@key] citation keys in manuscript_draft_v0.6.md by first appearance
(document order = md line order, tables in place), emit numbered text + ordered
references_final.md. Strict 1..N gate included."""
import re, os

REPO = r"C:\Users\Administrator\Desktop\stad\stad-igf2bp-audit"
M = os.path.join(REPO, "manuscript", "manuscript_draft_v0.6.md")
REF_OUT = os.path.join(REPO, "manuscript", "references_final.md")

# key -> entry text (MDPI style). Order here = pool order (narrative order); resolver assigns by first appearance.
POOL = [
("tcga", "Cancer Genome Atlas Research Network. Comprehensive molecular characterization of gastric adenocarcinoma. *Nature* **2014**, *513*, 202–209. https://doi.org/10.1038/nature13480"),
("rbp_review", "Liu, S.; Ma, Z.; Ji, B.; Zhu, J.; Yao, S.; Terai, S.; Tuo, B.; Li, T.; Liu, X. RNA-binding proteins as epithelial transcriptome orchestrators in gastric cancer: Immune-metabolic crosstalk and therapeutic vulnerability. *Int. J. Mol. Med.* **2026**, *57*, 156. https://doi.org/10.3892/ijmm.2026.5827"),
("m6a_review", "Pádua, D.; Mesquita, P.; Almeida, R. The Epitranscriptomic Landscape of Gastric Cancer Stem Cells: The Emerging Role of m(6)A RNA Modifications. *Cancers* **2025**, *17*, 3589. https://doi.org/10.3390/cancers17213589"),
("kim", "Kim, M.-C.; Park, Y.-M.; An, J.-H.; Lee, Y.; Lee, J.-C.; Jung, S.-J.; Lee, J.-H. IGF2BP Family Expression and Survival in Lung Adenocarcinoma and Lung Squamous Cell Carcinoma. *Genes* **2026**, *17*, 1540. https://doi.org/10.3390/genes17121540"),
("xena", "Goldman, M.J.; Craft, B.; Hastie, M.; Repečka, K.; McDade, F.; Kamath, A.; Banerjee, A.; Luo, Y.; Rogers, D.; Brooks, A.N.; et al. Visualizing and interpreting cancer genomics data via the Xena platform. *Nat. Biotechnol.* **2020**, *38*, 675–678. https://doi.org/10.1038/s41587-020-0092-7"),
("cbio", "Cerami, E.; Gao, J.; Dogrusoz, U.; Gross, B.E.; Sumer, S.O.; Aksoy, B.A.; Jacobsen, A.; Byrne, C.J.; Heuer, M.L.; Larsson, E.; et al. The cBio cancer genomics portal: An open platform for exploring multidimensional cancer genomics data. *Cancer Discov.* **2012**, *2*, 401–404. https://doi.org/10.1158/2159-8290.CD-12-0095"),
("harrell", "Harrell, F.E., Jr.; Lee, K.L.; Mark, D.B. Multivariable prognostic models: Issues in developing models, evaluating assumptions and adequacy, and measuring and reducing errors. *Stat. Med.* **1996**, *15*, 361–387. https://doi.org/10.1002/(SICI)1097-0258(19960229)15:4<361::AID-SIM168>3.0.CO;2-4"),
("lifelines", "Davidson-Pilon, C. lifelines: Survival analysis in Python. *J. Open Source Softw.* **2019**, *4*, 1317. https://doi.org/10.21105/joss.01317"),
("bh", "Benjamini, Y.; Hochberg, Y. Controlling the false discovery rate: A practical and powerful approach to multiple testing. *J. R. Stat. Soc. B* **1995**, *57*, 289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x"),
("yang", "Cheong, J.-H.; Yang, H.-K.; Kim, H.; Kim, W.H.; Kim, Y.-W.; Kook, M.-C.; Park, Y.-K.; Kim, H.-H.; Lee, H.S.; Lee, K.-H.; et al. Predictive test for chemotherapy response in resectable gastric cancer: A multi-cohort, retrospective analysis. *Lancet Oncol.* **2018**, *19*, 629–638. https://doi.org/10.1016/S1470-2045(18)30108-6"),
("cristescu", "Cristescu, R.; Lee, J.; Nebozhyn, M.; Kim, K.M.; Ting, J.C.; Wong, S.S.; Liu, J.; Yue, Y.G.; Wang, J.; Yu, K.; et al. Molecular analysis of gastric cancer identifies subtypes associated with distinct clinical outcomes. *Nat. Med.* **2015**, *21*, 449–456. https://doi.org/10.1038/nm.3850"),
("ooi", "Ooi, C.H.; Ivanova, T.; Wu, J.; Lee, M.; Tan, I.B.; Tao, J.; Ward, L.; Koo, J.H.; Gopalakrishnan, V.; Zhu, Y.; et al. Oncogenic pathway combinations predict clinical prognosis in gastric cancer. *PLoS Genet.* **2009**, *5*, e1000676. https://doi.org/10.1371/journal.pgen.1000676"),
("gseapy", "Fang, Z.; Liu, X.; Peltz, G. GSEApy: A comprehensive package for performing gene set enrichment analysis in Python. *Bioinformatics* **2023**, *39*, btac757. https://doi.org/10.1093/bioinformatics/btac757"),
("gsea", "Subramanian, A.; Tamayo, P.; Mootha, V.K.; Mukherjee, S.; Ebert, B.L.; Gillette, M.A.; Paulovich, A.; Pomeroy, S.L.; Golub, T.R.; Lander, E.S.; et al. Gene set enrichment analysis: A knowledge-based approach for interpreting genome-wide expression profiles. *Proc. Natl. Acad. Sci. USA* **2005**, *102*, 15545–15550. https://doi.org/10.1073/pnas.0506580102"),
("hallmark", "Liberzon, A.; Birger, C.; Thorvaldsdóttir, H.; Ghandi, M.; Mesirov, J.P.; Tamayo, P. The Molecular Signatures Database (MSigDB) hallmark gene set collection. *Cell Syst.* **2015**, *1*, 417–425. https://doi.org/10.1016/j.cels.2015.12.004"),
("hpa", "Uhlén, M.; Fagerberg, L.; Hallström, B.M.; Lindskog, C.; Oksvold, P.; Mardinoglu, A.; Sivertsson, Å.; Kampf, C.; Sjöstedt, E.; Asplund, A.; et al. Tissue-based map of the human proteome. *Science* **2015**, *347*, 1260419. https://doi.org/10.1126/science.1260419"),
("ding", "Ding, N.; Cao, G.; Wang, Z.; Xu, S.; Chen, W. Tumor suppressive function of IGF2BP1 in gastric cancer through decreasing MYC. *Cancer Sci.* **2024**, *115*, 427–438. https://doi.org/10.1111/cas.16047"),
("luo", "Luo, F.; Lin, K. N(6)-methyladenosine (m(6)A) reader IGF2BP1 accelerates gastric cancer aerobic glycolysis in c-Myc-dependent manner. *Exp. Cell Res.* **2022**, *417*, 113176. https://doi.org/10.1016/j.yexcr.2022.113176"),
("jiangTRIM29", "Jiang, T.; Xia, Y.; Li, Y.; Lu, C.; Lin, J.; Shen, Y.; Lv, J.; Xie, L.; Gu, C.; Xu, Z.; et al. TRIM29 promotes antitumor immunity through enhancing IGF2BP1 ubiquitination and subsequent PD-L1 downregulation in gastric cancer. *Cancer Lett.* **2024**, *581*, 216510. https://doi.org/10.1016/j.canlet.2023.216510"),
("tang", "Tang, B.; Bi, L.; Xu, Y.; Cao, L.; Li, X. N(6)-Methyladenosine (m(6)A) Reader IGF2BP1 Accelerates Gastric Cancer Development and Immune Escape by Targeting PD-L1. *Mol. Biotechnol.* **2024**, *66*, 2850–2859. https://doi.org/10.1007/s12033-023-00896-8"),
("chenPHGDH", "Chen, S.; Li, T.; Liu, D.; Liu, Y.; Long, Z.; Wu, Y.; Zhong, Y.; Zhao, J.; Wu, T.; He, W.; et al. Interaction of PHGDH with IGF2BP1 facilitates m6A-dependent stabilization of TCF7L2 mRNA to confer multidrug resistance in gastric cancer. *Oncogene* **2025**, *44*, 2064–2077. https://doi.org/10.1038/s41388-025-03374-4"),
("heSOX18", "He, R.; Zhang, Y.; Liu, S.; Lin, X.; Lin, P.; Pan, X.; Lin, Y.; Zhu, G.; Ye, J.; Lin, X.; et al. Methylation-driven SOX18 nuclear translocation by IGF2BP1-stabilized METTL21A promotes lymphatic metastasis in gastric cancer. *Oncogene* **2026**, *45*, 4954–4971. https://doi.org/10.1038/s41388-026-04013-2"),
("ningHP", "Ning, J.; Guan, X.; Hao, X.; Zhang, J.; Li, D.; Xiong, Y.; Zhang, W.; Han, X.; Lang, Y.; Zhou, M.; et al. Helicobacter pylori-Induced Persistent IGF2BP1 Activation Promotes Ferroptosis Resistance in Gastric Tumorigenesis. *Adv. Sci.* **2026**, *13*, e77677. https://doi.org/10.1002/advs.77677"),
("sunCircNF1", "Sun, Y.; Ge, Y.; Xia, Z.; Guo, C.; Zhang, J.; Wang, Z.; Wang, Z. CircNF1 promotes gastric cancer metastasis by stabilizing HMGA2 mRNA through IGF2BP1 interaction. *Front. Immunol.* **2026**, *17*, 1767319. https://doi.org/10.3389/fimmu.2026.1767319"),
("ouyang", "Ouyang, J.; Li, J.; Li, D.; Jiang, J.; Hao, T.; Xia, Y.; Lu, X.; Zhang, C.; He, Y. IGF2BP2 Promotes Epithelial to Mesenchymal Transition and Metastasis through Stabilizing HMGA1 mRNA in Gastric Cancer. *Cancers* **2022**, *14*, 15381. https://doi.org/10.3390/cancers14215381"),
("liuIGF1R", "Liu, D.; Xia, A.D.; Wu, L.P.; Li, S.; Zhang, K.; Chen, D. IGF2BP2 promotes gastric cancer progression by regulating the IGF1R-RhoA-ROCK signaling pathway. *Cell. Signal.* **2022**, *94*, 110313. https://doi.org/10.1016/j.cellsig.2022.110313"),
("liCircRHBDD1", "Li, Y.; Wang, Z.; Gao, P.; Cao, D.; Dong, R.; Zhu, M.; Fei, Y.; Zuo, X.; Cai, J. CircRHBDD1 promotes immune escape via IGF2BP2/PD-L1 signaling and acts as a nanotherapeutic target in gastric cancer. *J. Transl. Med.* **2024**, *22*, 704. https://doi.org/10.1186/s12967-024-05498-9"),
("zhangHIF1", "Zhang, Q.; Liu, X.; Chen, Y.; Wang, R.; Zhao, S.; Tian, Y.; Li, S.; Liu, X. IGF2BP2 regulates gastric cancer radiotherapy resistance through HIF1α-mediated glycolysis. *Front. Oncol.* **2025**, *15*, 1512177. https://doi.org/10.3389/fonc.2025.1512177"),
("caiRBM15", "Cai, X.; Li, X.; Zhang, M.; Dong, Z.; Weng, Y.; Yu, W. RBM15 promotes lipogenesis and malignancy in gastric cancer by regulating N6-Methyladenosine modification of ACLY mRNA in an IGF2BP2-dependent manner. *Biochim. Biophys. Acta Mol. Cell Biol. Lipids* **2025**, *1870*, 159580. https://doi.org/10.1016/j.bbalip.2024.159580"),
("duHES1", "Du, J.; Li, L.; Chen, B.; Chen, Y.; Wang, Q.; Ma, J. Transcriptional and post-transcriptional convergence of HES1 and IGF2BP2 sustains CSF2-dependent metabolic adaptability in gastric Cancer. *Cell. Signal.* **2026**, *138*, 112234. https://doi.org/10.1016/j.cellsig.2025.112234"),
("ishii", "Ishii, S.; Yamashita, K.; Harada, H.; Ushiku, H.; Tanaka, T.; Nishizawa, N.; Yokoi, K.; Washio, M.; Ema, A.; Mieno, H.; et al. The H19-PEG10/IGF2BP3 axis promotes gastric cancer progression in patients with high lymph node ratios. *Oncotarget* **2017**, *8*, 74567–74581. https://doi.org/10.18632/oncotarget.20209"),
("zhoumiR34a", "Zhou, Y.; Huang, T.; Siu, H.L.; Wong, C.C.; Dong, Y.; Wu, F.; Zhang, B.; Wu, W.K.; Cheng, A.S.; Yu, J.; et al. IGF2BP3 functions as a potential oncogene and is a crucial target of miR-34a in gastric carcinogenesis. *Mol. Cancer* **2017**, *16*, 77. https://doi.org/10.1186/s12943-017-0647-2"),
("zhangmiR125a", "Zhang, J.; Ding, F.; Jiao, D.; Li, Q.; Ma, H. The Aberrant Expression of MicroRNA-125a-5p/IGF2BP3 Axis in Advanced Gastric Cancer and Its Clinical Relevance. *Technol. Cancer Res. Treat.* **2020**, *19*, 1533033820917332. https://doi.org/10.1177/1533033820917332"),
("linLactate", "Lin, K.; Lin, X.; Luo, F. IGF2BP3 boosts lactate generation to accelerate gastric cancer immune evasion. *Apoptosis* **2024**, *29*, 2147–2160. https://doi.org/10.1007/s10495-024-02020-w"),
("maARPC1B", "Ma, J.; Wang, L.; Liu, T.; Yang, R.; Chen, Y. ARPC1B promotes gastric cancer tumorigenesis via IGF2BP3-mediated stabilization of HK2 mRNA and glycolytic reprogramming. *Eur. J. Med. Res.* **2026**, *31*, 573. https://doi.org/10.1186/s40001-026-04087-4"),
("yangSLC7A11", "Yang, Y.; Ye, H.; Qin, S.; Lin, M.; Liu, Y.; Li, X. M6A reader IGF2BP3 stabili1zes [sic] SLC7A11 to antagonize ferroptosis and promote gastric tumorigenesis. *Cell. Signal.* **2026**, *139*, 112295. https://doi.org/10.1016/j.cellsig.2025.112295"),
("yuTNPO3", "Yu, T.; Ran, L.; Zhao, H.; Yin, P.; Li, W.; Lin, J.; Mao, H.; Cai, D.; Ma, Q.; Pan, X.; et al. Circular RNA circ-TNPO3 suppresses metastasis of GC by acting as a protein decoy for IGF2BP3 to regulate the expression of MYC and SNAIL. *Mol. Ther. Nucleic Acids* **2021**, *26*, 649–664. https://doi.org/10.1016/j.omtn.2021.08.029"),
("zhuRBM15", "Zhu, X.; Chen, H.; Xu, K.; Liu, Y.; Li, H.; Sang, Y.; Zhao, Y.; Liu, X.; Wang, X.; Cui, X.; et al. RBM15 Enhances 5-Fluorouracil Drug Sensitivity and Suppresses Gastric Cancer Progression by Modulating N6-Methyladenosine Modification of ECT2-Dependent IGF2BP3. *Research* **2026**, *9*, 1108. https://doi.org/10.34133/research.1108"),
("chenMeta", "Chen, L.; Xie, Y.; Li, X.; Gu, L.; Gao, Y.; Tang, L.; Chen, J.; Zhang, X. Prognostic value of high IMP3 expression in solid tumors: A meta-analysis. *Onco. Targets Ther.* **2017**, *10*, 2849–2863. https://doi.org/10.2147/OTT.S128810"),
("leeIMP3", "Lee, D.; Yu, E.J.; Ham, I.H.; Hur, H. Clinicopathological Implication of Insulin-like Growth Factor-II mRNA-Binding Protein 3 (IMP3) Expression in Gastric Cancer. *Anticancer Res.* **2017**, *37*, 135–142."),
("geNFAT", "Ge, L.; Rui, Y.; Wang, C.; Wu, Y.; Wang, H.; Wang, J. The RNA m(6)A reader IGF2BP3 regulates NFAT1/IRF1 axis-mediated anti-tumor activity in gastric cancer. *Cell Death Dis.* **2024**, *15*, 192. https://doi.org/10.1038/s41419-024-06566-0"),
("liangMeth", "Liang, Y.; Zhang, C.; Dai, D.Q. Identification of DNA methylation-regulated differentially-expressed genes and related pathways using Illumina 450K BeadChip and bioinformatic analysis in gastric cancer. *Pathol. Res. Pract.* **2019**, *215*, 152570. https://doi.org/10.1016/j.prp.2019.152570"),
("tsurutaHepatoid", "Tsuruta, S.; Ohishi, Y.; Fujiwara, M.; Ihara, E.; Ogawa, Y.; Oki, E.; Nakamura, M.; Oda, Y. Gastric hepatoid adenocarcinomas are a genetically heterogenous group; most tumors show chromosomal instability, but MSI tumors do exist. *Hum. Pathol.* **2019**, *88*, 27–38. https://doi.org/10.1016/j.humpath.2019.03.006"),
("xiaoTRPM2", "Xiao, J.; Lin, L.; Luo, D.; Shi, L.; Chen, W.; Fan, H.; Li, Z.; Ma, X.; Ni, P.; Yang, L.; et al. Long noncoding RNA TRPM2-AS acts as a microRNA sponge of miR-612 to promote gastric cancer progression and radioresistance. *Oncogenesis* **2020**, *9*, 29. https://doi.org/10.1038/s41389-020-0215-2"),
("liuPGx", "Liu, X.; Chen, Z.; Zhao, X.; Huang, M.; Wang, C.; Peng, W.; Yin, J.; Li, J.; He, G.; Li, X.; et al. Effects of IGF2BP2, KCNQ1 and GCKR polymorphisms on clinical outcome in metastatic gastric cancer treated with EOF regimen. *Pharmacogenomics* **2015**, *16*, 959–970. https://doi.org/10.2217/pgs.15.49"),
("royston", "Royston, P.; Altman, D.G.; Sauerbrei, W. Dichotomizing continuous predictors in multiple regression: A bad idea. *Stat. Med.* **2006**, *25*, 127–141. https://doi.org/10.1002/sim.2331"),
("dsGSE84437", "Gene Expression Omnibus. Molecular subtypes in gastric cancer (GSE84437) [Data set]. Available online: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84437 (accessed on 3 December 2026)."),
("dsGSE62254", "Gene Expression Omnibus. Molecular analysis of gastric cancer identifies discrete subtypes associated with distinct clinical characteristics and survival outcomes: the ACRG (Asian Cancer Research Group) study [gastric tumors] (GSE62254) [Data set]. Available online: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62254 (accessed on 3 December 2026)."),
("dsGSE15459", "Gene Expression Omnibus. Gastric Cancer Project '08 (Singapore Patient Cohort) (GSE15459) [Data set]. Available online: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15459 (accessed on 3 December 2026)."),
("dsHPA", "Human Protein Atlas. Tissue and cell protein expression, version 26.0 [Data set]. Available online: https://www.proteinatlas.org (accessed on 7 December 2026)."),
]
pool_keys = [k for k, _ in POOL]
pool_pos = {k: i for i, (k, _) in enumerate(POOL)}
# 短键别名（md 内书写用短名，池内为全名）
ALIAS = {"jiang": "jiangTRIM29", "chen": "chenPHGDH", "he": "heSOX18", "ning": "ningHP", "sun": "sunCircNF1",
         "liu": "liuIGF1R", "li": "liCircRHBDD1", "zhang": "zhangHIF1", "cai": "caiRBM15", "du": "duHES1",
         "zhou": "zhoumiR34a", "zhangmiR": "zhangmiR125a", "lin": "linLactate", "ma": "maARPC1B",
         "yangSLC": "yangSLC7A11", "yu": "yuTNPO3", "zhu": "zhuRBM15", "liang": "liangMeth",
         "tsuruta": "tsurutaHepatoid", "xiao": "xiaoTRPM2", "xiaoTRPM": "xiaoTRPM2", "liuPGx": "liuPGx"}
pool_pos.update({a: pool_pos[b] for a, b in ALIAS.items() if b in pool_pos})
pool_keys_alias = pool_keys

t = open(M, encoding="utf-8").read()

# ---- IDEMPOTENCE PRE-STEP: 若 References 已是数字列表，先反解为键（防重跑只认新键）----
_mrefs = re.search(r"## References\n\n(.*?)(?=\n\n---|\Z)", t, re.S)
if _mrefs and "[@REFS]" not in _mrefs.group(1):
    _entries = re.findall(r"^(\d+)\.\s+(.+?)(?=\n\d+\.\s|\Z)", _mrefs.group(1), re.S | re.M)
    _n2k = {}
    for _num, _text in _entries:
        _tc = _text.replace("**", "").replace("*", "").strip()[:70]
        _best = None
        for _k, _et in POOL:
            _et2 = _et.replace("**", "").replace("*", "")
            if _et2[:70] == _tc or (_tc[:40] and _tc[:40] in _et2):
                _best = _k; break
        if _best is None:
            _dm = re.search(r"10\.\d{4,5}/\S+", _tc)
            if _dm:
                for _k, _et in POOL:
                    if _dm.group(0) in _et: _best = _k; break
        _n2k[int(_num)] = _best
    if all(_n2k.values()) and len(_n2k) >= 2:
        def _rev(m_):
            _keys = []
            for _p in m_.group(1).split(","):
                _p = _p.strip()
                if "–" in _p:
                    _a, _b = _p.split("–"); _keys.extend(range(int(_a), int(_b)+1))
                else: _keys.append(int(_p))
            return "[" + " ".join("@" + _n2k[_k] for _k in _keys) + "]"
        _body_end = t.find("## References")
        _body, _rest = t[:_body_end], t[_body_end:]
        _body2, _n = re.subn(r"\[([0-9][0-9,–]*)\]", _rev, _body)
        _rest2 = re.sub(r"(## References\n\n).*?(?=\n\n---|\Z)", r"\1[@REFS]\n", _rest, flags=re.S)
        t = _body2 + _rest2
        print(f"[idempotence] reversed {_n} numeric groups -> keys")
    else:
        print("[idempotence] ref list unmatched — left as-is")

# walk in document order; find bracket groups containing @keys
bracket = re.compile(r"\[([^\[\]]*)\]")
order = []          # keys in first-appearance order
num = {}            # key -> number

def expand_tokens(content):
    """content like '@a @b–@c' -> flat key list (ranges via pool order)."""
    out = []
    for tok in content.split():
        if "–" in tok:
            a, b = tok.split("–")
            ka, kb = a.lstrip("@"), b.lstrip("@")
            pa, pb = pool_pos[ka], pool_pos[kb]
            if pa > pb: ka, kb, pa, pb = kb, ka, pb, pa
            out.extend(pool_keys[pa:pb+1])
        elif tok.startswith("@"):
            out.append(tok[1:])
    return out

def repl(m):
    content = m.group(1)
    if content.strip() == "@REFS":
        return m.group(0)  # reference-list placeholder, replaced later
    if not content.strip().startswith("@"):
        return m.group(0)  # not a citation bracket
    keys = expand_tokens(content)
    for k in keys:
        if k in ALIAS: k = ALIAS[k]
        if k not in num:
            num[k] = len(order) + 1
            order.append(k)
    nums = [num[ALIAS.get(k, k)] for k in keys]
    # compress consecutive
    nums_sorted = sorted(nums)
    parts, i = [], 0
    while i < len(nums_sorted):
        j = i
        while j + 1 < len(nums_sorted) and nums_sorted[j+1] == nums_sorted[j] + 1:
            j += 1
        if j > i: parts.append(f"{nums_sorted[i]}–{nums_sorted[j]}")
        else: parts.append(str(nums_sorted[i]))
        i = j + 1
    return "[" + ",".join(parts) + "]"

t2 = bracket.sub(repl, t)

# replace [@REFS] with numbered list
entries_lines = []
for n, k in enumerate(order, 1):
    entries_lines.append(f"{n}. " + dict(POOL)[k])
ref_block = "\n".join(entries_lines)
assert "[@REFS]" in t2
t2 = t2.replace("[@REFS]", ref_block)

open(M, "w", encoding="utf-8").write(t2)
open(REF_OUT, "w", encoding="utf-8").write("# References — resolved by first appearance (v0.4)\n\n" + ref_block + "\n")

uncited = [k for k in pool_keys if k not in num]
print("N =", len(order), "| uncited pool keys:", uncited or "none")
print("order:", order[:8], "...")
print("resolved ->", M)
