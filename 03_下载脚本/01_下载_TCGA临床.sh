#!/usr/bin/env bash
# ============================================================================
# 01_下载_TCGA临床.sh v2.4 — TCGA-CDR + PanCan 吸烟史 + GDC 412 barcode 清单
# v2.4（冻结审查 §3）：末尾新增 gdc_stad_barcodes.txt 生成（供 02a 检查④），
#   期望 412 个 15 位 barcode（审查人 2026-12-03 实测）。
# 用法: bash 01_下载_TCGA临床.sh [数据根目录]
# ============================================================================
cd "$(dirname "$0")" && source ./00_代理环境.sh "$1"
cd "$DATA" || exit 1

# 1) TCGA-CDR（Liu et al. Cell 2018；OS/PFI 官方推荐源；期望 md5 a4591b2dcee39591f59e5e25a6ce75fa）
$CURL "https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81" \
  > "TCGA-CDR-SupplementalTableS1.xlsx"
md5sum "TCGA-CDR-SupplementalTableS1.xlsx"

# 2) PanCan 吸烟史（期望 md5 ffcb35edda305dd8d615497f9214eb92，18,633,685 B）——续传循环（18MB 级实测会断）
for ATT in 1 2 3 4 5 6; do
  ACT=$(stat -c%s "clinical_PANCAN_patient_with_followup.tsv" 2>/dev/null || echo 0)
  [ "$ACT" -ge 18633685 ] && break
  curl -sL -C - -o "clinical_PANCAN_patient_with_followup.tsv" -x http://127.0.0.1:21080 --ssl-no-revoke \
    "https://api.gdc.cancer.gov/data/0fc78496-818b-4896-bd83-52db1f533c5c" || true
  ACT2=$(stat -c%s "clinical_PANCAN_patient_with_followup.tsv" 2>/dev/null || echo 0)
  [ "$ACT2" -lt "$ACT" ] && echo "  !! 字节数倒退，异常终止"
  sleep 3
done
md5sum "clinical_PANCAN_patient_with_followup.tsv"

# 3) GDC API 直查 STAD 生命状态分桶（交叉核对；期望 alive 249 / dead 163 / 文件 412）
$CURL "https://api.gdc.cancer.gov/files?filters=%7B%22op%22%3A%22and%22%2C%22content%22%3A%5B%7B%22op%22%3A%22%3D%22%2C%22content%22%3A%7B%22field%22%3A%22cases.project.project_id%22%2C%22value%22%3A%22TCGA-STAD%22%7D%7D%2C%7B%22op%22%3A%22%3D%22%2C%22content%22%3A%7B%22field%22%3A%22files.data_type%22%2C%22value%22%3A%22Gene+Expression+Quantification%22%7D%7D%2C%7B%22op%22%3A%22%3D%22%2C%22content%22%3A%7B%22field%22%3A%22cases.samples.sample_type%22%2C%22value%22%3A%22Primary+Tumor%22%7D%7D%5D%7D&size=1&facets=cases.demographic.vital_status&format=json" \
  > "gdc_stad_vital_facets.json"
grep -o '"doc_count":[0-9]*' "gdc_stad_vital_facets.json" | head -4

# 4) GDC STAD 412 主发瘤 15 位 barcode 清单（供 02a 检查④；期望 412，审查人实测）
$CURL "https://api.gdc.cancer.gov/files?filters=%7B%22op%22%3A%22and%22%2C%22content%22%3A%5B%7B%22op%22%3A%22%3D%22%2C%22content%22%3A%7B%22field%22%3A%22cases.project.project_id%22%2C%22value%22%3A%22TCGA-STAD%22%7D%7D%2C%7B%22op%22%3A%22%3D%22%2C%22content%22%3A%7B%22field%22%3A%22files.data_type%22%2C%22value%22%3A%22Gene+Expression+Quantification%22%7D%7D%2C%7B%22op%22%3A%22%3D%22%2C%22content%22%3A%7B%22field%22%3A%22cases.samples.sample_type%22%2C%22value%22%3A%22Primary+Tumor%22%7D%7D%5D%7D&size=500&fields=file_id,cases.samples.submitter_id&format=json" \
  > "gdc_stad_files.json"
PYTHON="${PYTHON:-python}"
"$PYTHON" - <<'PYEOF'
import json
d = json.load(open('gdc_stad_files.json', encoding='utf-8'))
s = set()
for h in d['data']['hits']:
    for c in h.get('cases', []):
        for x in c.get('samples', []):
            if isinstance(x, dict) and x.get('submitter_id'):
                s.add(x['submitter_id'][:15])
open('gdc_stad_barcodes.txt', 'w').write('\n'.join(sorted(s)))
print('barcodes:', len(s))
assert len(s) == 412, f"期望 412 个主发瘤 barcode，实际 {len(s)} —— 停下人工排查"
print("assert 412 PASS")
PYEOF
echo "期望 barcodes: 412（断言失败即停止）"
