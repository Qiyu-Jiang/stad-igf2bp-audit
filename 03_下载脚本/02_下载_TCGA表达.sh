#!/usr/bin/env bash
# ============================================================================
# 02_下载_TCGA表达.sh v2 — EB++ pancanatlas 合并表达矩阵（1.88GB，断点续传）
# v2 修复（审查 §4）：v1 的 `curl -C - ... >> "$F"` 在无 -o 时 -C - 无法定位续传
#   偏移，代理一断下轮会把整文件重新追加（3 小时白跑且 md5 必错）。
#   v2：cd 到数据目录后用相对文件名 -o（相对路径绕开 MSYS 路径转换问题），
#   每轮 stat 校验字节数且禁止倒退，删除 >> 追加模式。
# 用法: bash 02_下载_TCGA表达.sh [数据根目录]
# 期望 md5: 02e72c33071307ff6570621480d3c90b（PanCanAtlas 官方清单背书）
# 预计 2.5–3.5h。中断后重跑同一命令即续传。
# 注: 若切换代理节点后 xenahubs.net 恢复可达，可改走 Xena STAD HiSeqV2
#     （~70MB，与模板 GSEA 源同口径）。2026-12-03 实测本机代理下 Xena 四路全断
#     （xenahubs TLS exit35 / S3 403），故 EB++ 定案为主源。EB++ 已是 log2 尺度，
#     分析中不得二次取 log。
# ============================================================================
cd "$(dirname "$0")" && source ./00_代理环境.sh "$1"
cd "$DATA" || exit 1

F="EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv"
TARGET=1882540959

for ATTEMPT in 1 2 3 4 5 6 7 8; do
  SIZE=$(stat -c%s "$F" 2>/dev/null || echo 0)
  echo "[attempt $ATTEMPT] $(date +%H:%M:%S) 累计: $SIZE / $TARGET B"
  [ "$SIZE" -ge "$TARGET" ] && break
  # 关键修复：cd 后用相对文件名 + -o，使 -C - 能正确定位续传偏移
  curl -sL -C - -o "$F" -x http://127.0.0.1:21080 --ssl-no-revoke \
    "https://api.gdc.cancer.gov/data/3586c0da-64d0-4b74-a449-5ff4d9136611" || true
  SIZE2=$(stat -c%s "$F" 2>/dev/null || echo 0)
  if [ "$SIZE2" -lt "$SIZE" ]; then echo "!! 字节数倒退($SIZE2<$SIZE)，异常终止检查"; exit 2; fi
  sleep 5
done

md5sum "$F"
echo "期望 md5: 02e72c33071307ff6570621480d3c90b"
echo "D1 维度校验（05_manifest校验.py 执行）: ~20531 行基因 × 全 TCGA 样本列；STAD 列数应≈412"
echo "尺度检查: EB++ 应为 log2(norm_count+1)（有负值/0–20 带小数 → 已 log，分析中不得二次取 log）"
