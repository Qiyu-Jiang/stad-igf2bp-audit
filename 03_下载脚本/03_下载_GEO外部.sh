#!/usr/bin/env bash
# ============================================================================
# 03_下载_GEO外部.sh v2.3 — 5 个 series matrix + 15459 OS 补充文件
# v2.3（审查 §3-6）：加断点续传循环（130MB 级单次必断；FTP 支持 Range）
# 结构（审查 v2.2 §2 已核清）：
#   GSE84437 = [I]76(GSE84426) + [II]357(GSE84433) + [III]50(GSE147163,无临床字段→剔除)
#   主分析 433 例（延世 Severance 单中心，209 死亡 48%，OS 单位月）
#   84433 敏感性 = 子系列限制分析（去掉 [I]），不写"中心间比较"
#   GSE29272 已裁定不需要（TCGA 自带 32 对 -01/-11 做方向检查）
# 用法: bash 03_下载_GEO外部.sh [数据根目录]
# ============================================================================
cd "$(dirname "$0")" && source ./00_代理环境.sh "$1"
cd "$DATA" || exit 1

declare -A M=(
  [GSE84437]="GSE84nnn/GSE84437,130863613,primary-external(433例=[I]76+[II]357延世单中心,209死亡48%,OS月;含[III]50例无临床→剔除)"
  [GSE84433]="GSE84nnn/GSE84433,95308268,subseries-II(357例,敏感性臂=子系列限制分析)"
  [GSE15459]="GSE15nnn/GSE15459,42511569,external(192例过QC;OS在suppl/GSE15459_outcome.xls)"
  [GSE62254]="GSE62nnn/GSE62254,85256104,external(300例ACRG;OS需Cristescu2015补充表手工取;series-matrix含表待D1 grep验证)"
)

for GSE in GSE84437 GSE84433 GSE15459 GSE62254; do
  IFS=',' read -r PATH_TAIL EXPECT ROLE <<< "${M[$GSE]}"
  URL="https://ftp.ncbi.nlm.nih.gov/geo/series/${PATH_TAIL}/matrix/${GSE}_series_matrix.txt.gz"
  echo "=== $GSE（角色: $ROLE）"
  # 断点续传循环（审查 §3-6）
  for ATT in 1 2 3 4 5 6; do
    ACTUAL=$(stat -c%s "${GSE}_series_matrix.txt.gz" 2>/dev/null || echo 0)
    [ "$ACTUAL" -ge "$EXPECT" ] && break
    curl -sL -C - -o "${GSE}_series_matrix.txt.gz" -x http://127.0.0.1:21080 --ssl-no-revoke "$URL" || true
    ACTUAL2=$(stat -c%s "${GSE}_series_matrix.txt.gz" 2>/dev/null || echo 0)
    [ "$ACTUAL2" -lt "$ACTUAL" ] && echo "  !! 字节数倒退，异常终止本条"
    sleep 3
  done
  ACTUAL=$(stat -c%s "${GSE}_series_matrix.txt.gz" 2>/dev/null || echo 0)
  echo "  期望 $EXPECT / 实际 $ACTUAL"
  [ "$ACTUAL" != "$EXPECT" ] && echo "  !! 大小不符，删除后重跑本条"
  gunzip -t "${GSE}_series_matrix.txt.gz" && echo "  gzip 完整性 OK"
  gunzip -c "${GSE}_series_matrix.txt.gz" | grep -c "series_matrix_table_begin" | xargs echo "  表达表标记数:"
done

# 15459 的 OS 补充文件（159,232 B，两次实测一致）
$CURL "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE15nnn/GSE15459/suppl/GSE15459_outcome.xls" > "GSE15459_outcome.xls"
stat -c%s "GSE15459_outcome.xls" && echo "  期望 159232"

echo "D1 待办提醒："
echo "  ① GSE84437: 433 例主分析(Y###T 每患者一条,审查已核 433 唯一患者); [III]147163 已剔除; Genomestudio quantile→线性强度须 log2"
echo "  ② GSE62254: grep series_matrix_table_begin 验证表达表(57303 同验证已证含表则同构预期); OS 表手工取(Cristescu 2015 非 OA 无 PMC); 中心构成核对(与 84437/15459 机构级重叠)"
echo "  ③ GSE15459: QC 剔除预设(原发表 192 过 QC;4 例 QC 失败+4 例非腺癌剔除,照模板对 GSE31210 处理)"
echo "全部完成后运行 05_manifest校验.py 生成 manifest.csv"
