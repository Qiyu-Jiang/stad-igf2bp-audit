#!/usr/bin/env bash
# ============================================================================
# 02a_Xena优先检查.sh v2.4 — Xena 主源执行件（冻结审查 §3 修订版）
# 失败分级（审查 §3"过于刚性"修正）：
#   · 仅当 8 轮续传后字节数仍不足或 gzip 损坏（**源不可用**）→ 自动转 EB++（exit 10/11）
#   · 内容类不一致（首行/列构成/行数/IGF2BP/交集/md5 指纹）→ 非零退出停人工裁决
#     （可能是良性数据集更新，如 416 肿瘤——不得自动改判白下 1.88GB 备灾源）
# 已知指纹（审查人独立完整下载 2026-12-03）：24,621,812 B；md5 69fc1900e286351bd54e431b556d7bca；
#   首行 sample；20,530 基因行+1 表头；415 个 -01 + 35 个 -11；IGF2BP1/2/3 450/450 无缺失。
# 检查1（md5 vs datapages）已废弃：datapages 本机不可达；md5 以审查人独立下载指纹为对照，
#   不一致 → exit 17 停人工裁决；本机 md5 无论异同均记入 manifest/SI 溯源。
# 用法: bash 02a_Xena优先检查.sh [数据根目录]
# ============================================================================
cd "$(dirname "$0")" && source ./00_代理环境.sh "$1"
cd "$DATA" || exit 1

F="TCGA_STAD_HiSeqV2_xena.txt.gz"
URL="https://tcga.xenahubs.net/download/TCGA.STAD.sampleMap/HiSeqV2.gz"
TARGET=24621812
EXPECT_MD5="69fc1900e286351bd54e431b556d7bca"

# --- 断点续传循环 ---
for ATTEMPT in 1 2 3 4 5 6 7 8; do
  SIZE=$(stat -c%s "$F" 2>/dev/null || echo 0)
  echo "[attempt $ATTEMPT] $(date +%H:%M:%S) 累计: $SIZE / $TARGET B"
  [ "$SIZE" -ge "$TARGET" ] && break
  curl -sL -C - -o "$F" -x http://127.0.0.1:21080 --ssl-no-revoke "$URL" || true
  SIZE2=$(stat -c%s "$F" 2>/dev/null || echo 0)
  [ "$SIZE2" -lt "$SIZE" ] && { echo "!! 字节数倒退($SIZE2<$SIZE) 异常终止"; exit 2; }
  sleep 5
done

# --- 源不可用判定（唯一自动转 EB++ 的两类）---
SIZE=$(stat -c%s "$F" 2>/dev/null || echo 0)
if [ "$SIZE" != "$TARGET" ]; then
  echo "!! 8 轮续传后字节数 $SIZE != $TARGET —— 源不可用 → 自动转 EB++（bash 02_下载_TCGA表达.sh）"; exit 10
fi
echo "检查① 字节数精确 ✓"
if ! gunzip -t "$F"; then
  echo "!! gzip CRC 损坏 —— 源不可用 → 自动转 EB++（bash 02_下载_TCGA表达.sh）"; exit 11
fi
echo "检查② gzip 完整性 ✓"

MINE=$(md5sum "$F" | awk '{print $1}')
echo "本机 md5: $MINE ｜ 审查人独立下载指纹: $EXPECT_MD5"
if [ "$MINE" != "$EXPECT_MD5" ]; then
  echo "!! 两机 md5 不一致 —— 停下人工裁决（不自动判负、不自动转 EB++；先确认 S3 对象是否更新）"; exit 17
fi
echo "md5 指纹一致 ✓（记入 manifest/SI 溯源）"

gunzip -c "$F" > "${F%.gz}.txt"
T="${F%.gz}.txt"

# --- 检查③ 首行 sample + 列构成（内容类不一致 → 停人工裁决）---
head -1 "$T" | grep -q "^sample" || { echo "!! 首行非 sample → 停人工裁决"; exit 12; }
C01=$(head -1 "$T" | tr '\t' '\n' | grep -cE '\-01$')
C11=$(head -1 "$T" | tr '\t' '\n' | grep -cE '\-11$')
COTHER=$(( $(head -1 "$T" | tr '\t' '\n' | tail -n +2 | wc -l) - C01 - C11 ))
echo "列构成: -01 $C01 (期望415) | -11 $C11 (期望35) | 其他 $COTHER (期望0)"
[ "$C01" = "415" ] && [ "$C11" = "35" ] && [ "$COTHER" = "0" ] || { echo "!! 列构成不符（或为良性更新）→ 停人工裁决"; exit 12; }

# --- 行数口径（显式）：数据行 = 20530 ---
DATA_ROWS=$(tail -n +2 "$T" | wc -l)
echo "数据行: $DATA_ROWS (期望 20530)"
[ "$DATA_ROWS" != "20530" ] && { echo "!! 行数口径不符 → 停人工裁决"; exit 14; }

# --- 检查⑤ IGF2BP1/2/3 行存在且缺失值 = 0（审查 §3：>0 也判失败）---
for G in IGF2BP1 IGF2BP2 IGF2BP3; do
  NMISS=$(grep -P "^$G\t" "$T" | awk -F'\t' '{c=0; for(i=2;i<=NF;i++) if($i=="" || $i=="NA") c++; print c+0}')
  if [ -z "$NMISS" ]; then echo "!! $G 行不存在 → 停人工裁决"; exit 15; fi
  echo "$G 缺失值: $NMISS"
  [ "$NMISS" != "0" ] && { echo "!! $G 存在缺失值 → 停人工裁决"; exit 15; }
done

# --- 检查④ 与 GDC 412 交集 ≥400（清单由 01 脚本生成）---
if [ -f "gdc_stad_barcodes.txt" ]; then
  NINTER=$(head -1 "$T" | tr '\t' '\n' | tail -n +2 | sed 's/\./-/g' | grep -Fxf "gdc_stad_barcodes.txt" | wc -l)
  echo "检查④ 与 GDC412 交集: $NINTER (要求 ≥400)"
  [ "$NINTER" -ge 400 ] || { echo "!! 交集不足 → 停人工裁决"; exit 16; }
else
  echo "检查④ 待 01 脚本生成 gdc_stad_barcodes.txt 后补验（不阻塞定源）"
fi

md5sum "$F" "$T"
echo "===> Xena 全部证据齐 → 主源定案；EB++ 仅备灾。检查④交集数 D1 补记 manifest。"
