#!/usr/bin/env bash
# ============================================================
# 09_confounder_download.sh
# 下载 FinnGen R12 混杂表型的汇总统计（供 09_confounder_check.R 使用）
#
# 背景：PhenoScanner 主机在本机不可达（curl 返回 000 / WebFetch 502），
#       且其 API 需 token（无法代为输入）。
#       替代方案：用 FinnGen R12 —— 与本项目结局完全同源、同祖源（Finnish）
#       的公开汇总统计，对 IV 做混杂关联检验。同一基因组版本（GRCh38），
#       按 rsID 精确匹配，比跨数据库的位置匹配更可靠。
#
# 用法: bash scripts/09_confounder_download.sh [并发数]
# ============================================================
set -u

ROOT="H:/脑积水11-13"
DEST="$ROOT/results/01_data/confounders"
BASE="https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release"
JOBS="${1:-4}"

# 混杂表型（PhenoScanner 常用混杂因子 → FinnGen R12 端点）
# 依据 finngen_R12_pheno_n.tsv 核实存在性与病例数
TRAITS=(
  "I9_HYPTENS|Hypertension (essential+secondary, 154630 cases)|hypertension"
  "BMI_IRN|Body-mass index, inverse-rank normalized (n=500348)|bmi"
  "RX_STATIN|Statin medication (183578 cases)|lipid_treatment"
  "RX_ANTIHYP|Antihypertensive medication (273281 cases)|antihypertensive"
  "CURRENT_SMOKER|Current smoker (77563 cases)|smoking_current"
  "EVER_SMOKER|Ever smoker (145409 cases)|smoking_ever"
  "I9_AF|Atrial fibrillation and flutter (63532 cases)|atrial_fibrillation"
  "I9_CHD|Major coronary heart disease event (56650 cases)|chd"
  "I9_STR|Stroke, excluding SAH (34110 cases)|stroke"
  "I9_MI_STRICT|Myocardial infarction, strict (31666 cases)|myocardial_infarction"
  "T2D|Type 2 diabetes (82878 cases)|type2_diabetes"
  "E4_OBESITY|Obesity (31499 cases)|obesity"
  "G6_SLEEPAPNO_INCLAVO|Sleep apnoea incl. obstructive (62722 cases)|sleep_apnoea"
  "F5_DEPRESSIO|Depression (59333 cases)|depression"
  "M13_OSTEOPOROSIS|Osteoporosis (10461 cases)|osteoporosis"
  "I9_CVD_HARD|Hard cardiovascular diseases (80527 cases)|cvd_hard"
  "I9_ATHSCLE|Atherosclerosis excl. cerebral/coronary (19807 cases)|atherosclerosis"
)

mkdir -p "$DEST"

echo "[$(date '+%F %T')] 开始下载 ${#TRAITS[@]} 个混杂表型 (并发 $JOBS)"
i=0
for spec in "${TRAITS[@]}"; do
  ep="${spec%%|*}"; rest="${spec#*|}"; label="${rest%%|*}"
  out="$DEST/finngen_R12_${ep}.gz"
  if [ -s "$out" ]; then
    echo "[$(date '+%F %T')] 已存在，跳过: $ep"
  else
    echo "[$(date '+%F %T')] 下载 $ep ($label)"
    curl -sS --retry 5 --retry-delay 5 --retry-all-errors \
         --connect-timeout 30 --max-time 1800 \
         -o "${out}.part" "$BASE/finngen_R12_${ep}.gz" \
      && mv "${out}.part" "$out" \
      || { echo "[$(date '+%F %T')] 失败: $ep"; rm -f "${out}.part"; }
  fi
  i=$((i+1))
  if [ $((i % JOBS)) -eq 0 ]; then wait; fi
done
wait

echo "[$(date '+%F %T')] 完成。已下载文件："
ls -la "$DEST"
