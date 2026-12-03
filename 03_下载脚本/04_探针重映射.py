#!/usr/bin/env python3
# ============================================================================
# 04_探针重映射.py v2 — 探针 → 基因符号映射
# v2 修复（审查 §4）：主方案改为 GEO 官方平台注释表（离线、可复现、版本可记录），
#   mygene.info 降为 fallback 且加 h.get("query") 防御。
# 规则（与模板一致）：唯一映射保留；同基因多探针 → 下游取中位（分析层）；
#   多符号歧义探针丢弃；注释版本记录进 SI。
# 用法:
#   v2 主模式: python 04_探针重映射.py --annot GPL570.annot <输出.tsv>
#             （annot 从 https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz 下载后解压）
#   fallback : python 04_探针重映射.py --mygene <探针列表.txt> <输出.tsv>
# ============================================================================
import sys, gzip, os, json, urllib.request

PROXY = {"http": "http://127.0.0.1:21080", "https": "http://127.0.0.1:21080"}

def from_annot(annot_path):
    """解析 GEO .annot 表：列含 ID 和 'Gene symbol'。歧义多符号探针丢弃。"""
    probe2sym, multi = {}, set()
    opener = gzip.open if annot_path.endswith(".gz") else open
    with opener(annot_path, "rt", encoding="utf-8", errors="ignore") as f:
        header_cols = None
        id_idx = sym_idx = None
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            if header_cols is None and "Gene symbol" in line:
                header_cols = line.rstrip("\n").split("\t")
                id_idx = header_cols.index("ID")
                sym_idx = header_cols.index("Gene symbol")
                continue
            if id_idx is None:
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(id_idx, sym_idx):
                continue
            probe, sym = parts[id_idx].strip(), parts[sym_idx].strip()
            if not probe or not sym or sym == "":
                continue
            syms = [s.strip() for s in sym.split("///") if s.strip()]
            if len(syms) == 1:
                if probe in probe2sym and probe2sym[probe] != syms[0]:
                    multi.add(probe)
                probe2sym[probe] = syms[0]
            elif len(syms) > 1:
                multi.add(probe)
    for p in multi:
        probe2sym.pop(p, None)
    return probe2sym, multi

def from_mygene(probes):
    """fallback：mygene.info POST /v3/query。防御式解析（审查指出 h["query"] 无防御）。"""
    out = {}
    for i in range(0, len(probes), 1000):
        chunk = probes[i:i+1000]
        body = json.dumps({"q": chunk, "scopes": ["reporter"],
                           "fields": "symbol", "species": "human"}).encode()
        req = urllib.request.Request("https://mygene.info/v3/query", data=body,
                                     headers={"Content-Type": "application/json"})
        opener = urllib.request.build_opener(urllib.request.ProxyHandler(PROXY))
        with opener.open(req, timeout=120) as r:
            resp = json.loads(r.read())
        sym_by_query = {}
        for h in resp.get("hits", []):
            q, s = h.get("query"), h.get("symbol")   # 防御式 get
            if q and s:
                sym_by_query.setdefault(q, set()).add(s)
        for p in chunk:
            ss = sym_by_query.get(p, set())
            out[p] = next(iter(ss)) if len(ss) == 1 else None  # 歧义 → None
    return {k: v for k, v in out.items() if v}

if __name__ == "__main__":
    args = sys.argv[1:]
    if args and args[0] == "--annot":
        annot, dst = args[1], args[2]
        mapping, multi = from_annot(annot)
        print(f"注释表: {annot}")
        print(f"唯一映射: {len(mapping)} 探针 | 歧义丢弃: {len(multi)}")
        with open(dst, "w", encoding="utf-8") as f:
            for k in sorted(mapping):
                f.write(f"{k}\t{mapping[k]}\n")
        # 注释版本记录（SI 要求）
        with open(dst + ".version.txt", "w", encoding="utf-8") as f:
            f.write(f"annot_file={os.path.basename(annot)}\n")
            f.write(f"annot_md5_requires_manifest\n")
            f.write(f"unique_mapped={len(mapping)}\nambiguous_dropped={len(multi)}\n")
        print(f"已写 {dst} 与版本记录")
    elif args and args[0] == "--mygene":
        plist, dst = args[1], args[2]
        probes = [l.split("\t")[0].strip() for l in open(plist, encoding="utf-8", errors="ignore")
                  if l.strip() and not l.startswith(("!", "#", "ID"))]
        probes = sorted(set(probes))
        print(f"探针总数: {len(probes)}（fallback 模式）")
        mapping = from_mygene(probes)
        with open(dst, "w", encoding="utf-8") as f:
            for k in sorted(mapping):
                f.write(f"{k}\t{mapping[k]}\n")
        print(f"映射: {len(mapping)} / {len(probes)}")
    else:
        print(__doc__)
        sys.exit(1)
