#!/usr/bin/env python3
# ============================================================================
# 05_manifest校验.py v2.3 — manifest 生成 + 期望值比对
# v2.3 修复（审查 §3-3）：① eb_dims 返回 2 值而调用处解包 3 值 → ValueError 被
#   try/except 吞掉、维度校验静默失效 → 改 nr, nc = eb_dims(...)；② 异常过滤只
#   匹配 "MISMATCH"，"SIZE-SHORT!" 不进异常列表 → 过滤条件补 SHORT。
# 用法: python 05_manifest校验.py <数据根目录>
# ============================================================================
import sys, os, csv, hashlib

EXPECT_MD5 = {
    "TCGA-CDR-SupplementalTableS1.xlsx": "a4591b2dcee39591f59e5e25a6ce75fa",
    "clinical_PANCAN_patient_with_followup.tsv": "ffcb35edda305dd8d615497f9214eb92",
}
XENA_MD5 = "69fc1900e286351bd54e431b556d7bca"   # 审查人独立下载指纹（主源）
EB_MD5 = "02e72c33071307ff6570621480d3c90b"     # EB++（备灾路径，仅当下载了才校验）
GEO_SIZES = {
    "GSE84437": 130863613,
    "GSE84433": 95308268,
    "GSE15459": 42511569,
    "GSE62254": 85256104,
    "GSE29272": 27663216,   # 已裁定不需要；若存在仍校验
}
XENA_SIZE = 24621812

def md5(path, buf=1 << 20):
    h = hashlib.md5()
    with open(path, "rb") as f:
        while chunk := f.read(buf):
            h.update(chunk)
    return h.hexdigest()

def eb_dims(path):
    """EB++ 维度（备灾路径）：行数（基因）、列数（样本）。仅读表头+行计数。"""
    nrows = 0
    ncols = 0
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        header = f.readline().rstrip("\n").split("\t")
        ncols = len(header) - 1
        for _ in f:
            nrows += 1
    return nrows, ncols

root = sys.argv[1]
rows = []
for name in sorted(os.listdir(root)):
    p = os.path.join(root, name)
    if not os.path.isfile(p):
        continue
    size = os.path.getsize(p)
    m = md5(p)
    status = "OK"
    if name == "TCGA_STAD_HiSeqV2_xena.txt.gz":
        status = "OK-md5" if m == XENA_MD5 else "XENA-MD5-MISMATCH!"   # 冻结审查：统一 MISMATCH 后缀，确保进异常列表人工复核
    elif name in EXPECT_MD5:
        status = "OK-md5" if m == EXPECT_MD5[name] else "MD5-MISMATCH!"
    elif name == "EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv":
        status = "OK-md5" if m == EB_MD5 else "MD5-MISMATCH!"
    base = name.replace("_series_matrix.txt.gz", "")
    if base in GEO_SIZES:
        status = "OK-size" if size == GEO_SIZES[base] else "SIZE-MISMATCH!"
    rows.append([name, size, m, status])

bad = [r for r in rows if ("MISMATCH" in r[3] or "SHORT" in r[3])]   # 审查 §3-3：补 SHORT

# EB++ 维度校验（备灾路径才走；审查 §3-3 要求行列数与 STAD 列数）
ebf = os.path.join(root, "EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv")
extra = []
if os.path.exists(ebf):
    try:
        nr, nc = eb_dims(ebf)   # 审查 §3-3：正确解包 2 值
        extra.append(f"EB++ 维度: {nr} 行(基因) × {nc} 列(样本)；STAD 列数 D1 与 GDC 清单对照(应≈412)")
        if nr < 20000:
            extra.append("  !! 基因行数异常(<20000)")
    except Exception as e:
        extra.append(f"  !! 维度校验失败: {e}")

out = os.path.join(root, "manifest.csv")
with open(out, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["文件", "字节数", "md5", "校验"])
    w.writerows(rows)
print(f"manifest 已写: {out}；文件 {len(rows)} 个；异常 {len(bad)} 个")
for r in bad:
    print("  !!", r[0], r[3])
for line in extra:
    print(line)
