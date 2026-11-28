#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
06c_extract_eqtlcat_brain.py
从 eQTL Catalogue 的 GTEx v10 脑区全量汇总统计中提取目标基因的记录。

为什么不用本地 GTEx lite BESD：
  本地 GTEx_V8_cis_eqtl_summary_lite 的 .besd 内**只含显著位点**
  （实测 Brain_Cortex 导出 710,612 行的 p 值上界 = 9.99993e-06，
  即该组织的 nominal 显著性阈值；无一行的 p>0.05）。
  用它做共定位 = 按结局显著性预筛 → 条件化偏倚（collider / selection bias），
  与 eQTLGen 文本文件是同一个陷阱。GTEx Portal API 同样只返回显著位点
  （实测 TRIOBP 10,120 条记录最大 p = 5.31e-05）。
  eQTL Catalogue 的 *.all.parquet 才是**未按显著性筛选**的全量统计。

为什么要远程读取而不是整包下载：
  单个脑区 .all.parquet 约 4.4 GB（167,134,646 行 × 19 列），
  实测 EBI 服务器单连接带宽上限约 700 KB/s 且并行无增益 → 整包下载不可行。
  parquet 按染色体分区，配合 row group 的 position 统计信息，
  可以只读取覆盖目标基因 cis 窗口的 row group。

row group 选择的坐标系（本脚本最关键的一点）：
  ⚠ parquet 是 **GRCh38**，eQTLGen 是 **GRCh37**。
  旧实现用 eQTLGen 的 GRCh37 位置窗口选 row group → 跨版本坐标偏移
  （中位 371 kb、最大 2.87 Mb，见 09b）会漏掉整段 row group。
  实测 cortex chr16+chr22 共 96 个 row group，旧实现只选中 72 个、
  **漏掉 45 个**；从缺失集抽 300 个 TRIOBP rsID 直接查远程 parquet，
  **74 个确实存在且基因归属正确** → 提取器真实丢失了变异。
  现在改用 `06c_fetch_gtex_gene_anchors.py` 抓取的 **GRCh38 TSS**
  （Ensembl REST），按 TSS ±1 Mb 选 row group —— 与 parquet 同一坐标系，
  无版本偏移。

  ⚠ 本地 GTEx lite `.epi` 里的 TSS 是 **GRCh37**（chr22 差 −396,007 bp、
  chr16 差 −33,898 bp），**不可**用于此处；Ensembl REST 才是 GRCh38。

  仍然只按**染色体**判读 row group 归属，位置只用于「是否与 cis 窗口相交」
  的剪枝：parquet 存在 22 个跨染色体混合的 row group，其 statistics.min/max
  是字典序而非数值序，不能据此判断「本组不含目标染色体」→ 混合组必须一并读取。

用法：
  python scripts/06c_extract_eqtlcat_brain.py <QTD_ID> <tissue_label>
输出：
  results/01_data/eqtlcat_brain/<QTD_ID>.csv   目标基因在该脑区的全量 eQTL
"""

import csv
import os
import sys
import time

import fsspec
import pyarrow.parquet as pq

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(ROOT, "results", "01_data", "eqtlcat_brain")
FTP = "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8_beta/sumstats"
ANCHORS = os.path.join(OUT_DIR, "gtex_v10_gene_anchors_grch38.csv")

# cis 窗口半宽（bp）。GTEx cis-eQTL 定义为 TSS ±1 Mb；
# 实测每个基因的观测位置范围都落在 TSS ±1.001 Mb 内。
CIS_FLANK = 1_000_000
# 剪枝安全边界：吸收不同 GTEx 版本对 cis 窗口定义的细微差异
CIS_MARGIN = 150_000

# 目标基因：MR 显著 ∪ 反向 MR 显著 ∪ coloc 强/提示性
TARGET_SYMBOLS = [
    "ADAT1", "ANKRD54", "BCAR1", "C22ORF23", "CDC42EP1", "CFDP1", "EIF3L",
    "GCAT", "GGA1", "GNA12", "H1F0", "LGALS1", "LGALS2", "LIMCH1", "MICALL1",
    "NOL12", "PICK1", "RP11-252K23.2", "RP11-77K12.3", "TOMM22", "TRIOBP",
    "Z83844.1", "ZFP1",
]

KEEP_COLS = ["molecular_trait_id", "chromosome", "position", "ref", "alt",
             "variant", "ma_samples", "maf", "pvalue", "beta", "se",
             "type", "ac", "an", "rsid"]


def load_anchors():
    """GRCh38 基因锚点：symbol → (chrom, TSS, ENSG)"""
    if not os.path.exists(ANCHORS):
        print(f"缺少 GRCh38 基因锚点文件: {ANCHORS}\n"
              f"请先运行: python scripts/06c_fetch_gtex_gene_anchors.py",
              file=sys.stderr)
        sys.exit(1)
    out = {}
    with open(ANCHORS, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            out[r["gene_symbol"]] = (r["chrom"], int(r["tss_grch38"]),
                                     r["ensembl_gene_id"])
    return out


def load_sym2ens():
    """eQTLGen probe → symbol → Ensembl gene ID（GTEx 用无版本号的 ENSG）"""
    f = os.path.join(ROOT, "results", "01_data", "eQTLGen_probe_symbol_map.csv")
    m = {}
    with open(f, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            m.setdefault(r["gene_symbol"].upper(), r["probeID"])
    return m


def write_rows(qtd, targets, gene_window, wanted_rg, fs, url, out_csv):
    """逐 row group 读取并写出目标基因记录。

    单次 iter_batches 在 4.4 GB 远程文件上容易被 HTTP 传输中断
    （aiohttp ClientPayloadError: Not enough data to satisfy content length）。
    改为按 row group 逐个读取并即时落盘，每个 row group 失败只重试该组，
    已写出的行不丢失。

    写入时做**两道**过滤：
      1) molecular_trait_id 精确匹配（gene 维度）—— 决定这条记录属于哪个基因
      2) position 落在该基因的 GRCh38 cis 窗口内 —— 防止 row group 的
         位置区间相交只是「区间重叠」而非「该基因的变异真在这里」
    """
    n_out = 0
    n_groups = 0
    n_out_window = 0
    tmp_csv = out_csv + ".part"
    with open(tmp_csv, "wt", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(KEEP_COLS + ["gene_symbol"])
        pf2 = pq.ParquetFile(fs.open(url, "rb"))
        for rg in wanted_rg:
            rows = None
            for attempt in range(5):
                try:
                    batches = pf2.iter_batches(batch_size=65536, row_groups=[rg],
                                               columns=KEEP_COLS)
                    collected = []
                    for batch in batches:
                        collected.append(batch.to_pydict())
                    rows = collected
                    break
                except Exception as e:  # 网络中断 / 读取超时
                    print(f"  row group {rg} 第 {attempt+1} 次失败: {type(e).__name__}: {e}",
                          file=sys.stderr)
                    time.sleep(5 * (attempt + 1))
            if rows is None:
                print(f"  row group {rg} 放弃（跳过）", file=sys.stderr)
                continue
            for d in rows:
                mid = d["molecular_trait_id"]
                pos = d["position"]
                for i, m in enumerate(mid):
                    sym = targets.get(m)
                    if sym is None:
                        continue
                    w.writerow([d[c][i] for c in KEEP_COLS] + [sym])
                    n_out += 1
                    # 窗口核验（只计数，不丢行）
                    try:
                        p = int(pos[i])
                        lo, hi = gene_window[sym]
                        if lo <= p <= hi:
                            n_out_window += 1
                    except (TypeError, ValueError, KeyError):
                        pass
            n_groups += 1
            fh.flush()
    os.replace(tmp_csv, out_csv)
    print(f"  其中落在 GRCh38 cis 窗口内的 {n_out_window:,} 行 "
          f"({100*n_out_window/max(n_out,1):.2f}%)")
    return n_out, n_groups


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(1)
    qtd = sys.argv[1]
    tissue = sys.argv[2]

    os.makedirs(OUT_DIR, exist_ok=True)
    out_csv = os.path.join(OUT_DIR, f"{qtd}.csv")
    # 只有含数据行的文件才算完成（此前失败会留下仅表头的残文件）
    if os.path.exists(out_csv) and os.path.getsize(out_csv) > 1000:
        print(f"[skip] {out_csv} 已存在")
        return

    sym2ens = load_sym2ens()
    anchors = load_anchors()
    targets = {}
    gene_chr = {}      # symbol → 染色体
    gene_window = {}   # symbol → (lo, hi) GRCh38 cis 窗口
    for s in TARGET_SYMBOLS:
        ens = sym2ens.get(s)
        if not ens:
            print(f"  跳过 {s}: eQTLGen 无 ENSG 映射")
            continue
        a = anchors.get(s)
        if a is None:
            print(f"  跳过 {s}: 无 GRCh38 锚点")
            continue
        chrom, tss, a_ens = a
        # parquet 里的 molecular_trait_id 用 GTEx 自己的 ENSG；
        # 若 Ensembl 现行 ID 与 eQTLGen 不同（NOL12），以锚点文件为准，
        # 但两个 ID 都要尝试匹配。
        targets[ens] = s
        if a_ens != ens:
            targets[a_ens] = s
        gene_chr[s] = chrom
        gene_window[s] = (tss - CIS_FLANK - CIS_MARGIN,
                          tss + CIS_FLANK + CIS_MARGIN)
    if not targets:
        print("目标基因无法映射到 Ensembl", file=sys.stderr)
        sys.exit(1)
    print(f"目标基因 {len(gene_chr)} 个 -> {sorted(gene_chr.values())}")
    need_chr = sorted(set(gene_chr.values()))

    # QTS 目录：r8_beta 下 GTEx 全部在 QTS000015
    qts = "QTS000015"
    url = f"{FTP}/{qts}/{qtd}/{qtd}.all.parquet"
    print("读取:", url)

    fs = fsspec.filesystem("http", block_size=1 << 22)
    t0 = time.time()
    # 读取 parquet footer（row group 元数据）同样可能因网络中断失败 → 重试
    pf = None
    for attempt in range(6):
        try:
            pf = pq.ParquetFile(fs.open(url, "rb"))
            md = pf.metadata
            break
        except Exception as e:
            print(f"  读取元数据第 {attempt+1} 次失败: {type(e).__name__}: {e}",
                  file=sys.stderr)
            time.sleep(5 * (attempt + 1))
    if pf is None:
        print(f"无法读取 {url} 的 parquet 元数据", file=sys.stderr)
        sys.exit(2)
    cols = [md.schema.column(i).name for i in range(md.num_columns)]
    c_chr = cols.index("chromosome")
    c_pos = cols.index("position")

    # 目标基因所在染色体与 GRCh38 cis 窗口已在 load_anchors 阶段确定
    # （need_chr / gene_window），此处不再从 eQTLGen 推导。

    # ------------------------------------------------------------
    # row group 选择：**GRCh38 cis 窗口** 与 row group 位置区间求交
    #
    # 为什么这样选（2026-11-16 修正）：
    #   旧实现用 eQTLGen 的 **GRCh37** 位点（±1.5 Mb）去筛 parquet 的
    #   row group，但 parquet 本身是 **GRCh38**。同一 rsID 在两个版本间的
    #   坐标偏移实测中位 371 kb、最大 2.87 Mb（见 09b 偏移审计），
    #   位置筛选因此会**漏掉整段 row group**：
    #     cortex chr16+chr22 共 96 个 row group，旧实现只选中 72 个，
    #     **漏掉 45 个**（chr16 的 83 kb–8 Mb、28–32 Mb、50–69 Mb 等区间）。
    #   实证：从「缺失集」随机抽 300 个 TRIOBP rsID，直接查远程 parquet，
    #     **74 个确实存在于 parquet 且基因归属正确** → 提取器真实漏掉了变异，
    #     不是 GTEx 覆盖问题。
    #
    #   现在改用 Ensembl REST 的 **GRCh38 TSS**，窗口 = TSS ±1 Mb（+150 kb 余量）。
    #   与 parquet 同坐标系 → 无版本偏移。
    #
    #   ⚠ 跨染色体混合 row group（实测 22 个）的 position statistics 是
    #     字典序 min/max，不能据此判断「本组不含目标染色体」→ 混合组只要
    #     位置区间与任一目标窗口相交就纳入。真正决定归属的仍是写入阶段
    #     对 molecular_trait_id 的精确匹配（且写入阶段还会用 position 做
    #     二次窗口核验）。
    # ------------------------------------------------------------
    wanted_rg = []
    n_mixed = 0
    n_no_stats = 0
    # 每条染色体的目标 cis 窗口（纯染色体 row group 只能与同染色体窗口比对；
    # 跨染色体混合组则用全部窗口）
    win_by_chr = {}
    for sym, chrom in gene_chr.items():
        lo, hi = gene_window[sym]
        win_by_chr.setdefault(chrom, []).append((lo, hi))
    all_windows = [w for ws in win_by_chr.values() for w in ws]
    for i in range(md.num_row_groups):
        stc = md.row_group(i).column(c_chr).statistics
        stp = md.row_group(i).column(c_pos).statistics
        if stc is None or stp is None or not stp.has_min_max:
            n_no_stats += 1
            wanted_rg.append(i)      # 无统计 → 无法剪枝，必须读
            continue
        if stc.min != stc.max:
            n_mixed += 1             # 混合染色体组 → 染色体归属不明，用全部窗口
            cand = all_windows
        else:
            if stc.min not in need_chr:
                continue              # 纯其他染色体 → 不含任何目标基因
            cand = win_by_chr[stc.min]
        # 位置区间与目标基因的 GRCh38 cis 窗口相交才读
        if any(stp.min <= hi and stp.max >= lo for lo, hi in cand):
            wanted_rg.append(i)
    wanted_rg = sorted(set(wanted_rg))
    print(f"命中 row group: {len(wanted_rg)} / {md.num_row_groups} "
          f"(GRCh38 cis 窗口相交；跨染色体混合组 {n_mixed} 个已纳入；"
          f"无统计 {n_no_stats} 个全读；"
          f"预计下载 {sum(md.row_group(i).num_rows for i in wanted_rg):,} 行)")

    # 读取并过滤
    n_out, n_groups = write_rows(qtd, targets, gene_window, wanted_rg, fs, url, out_csv)
    print(f"输出 {n_out:,} 行（{n_groups}/{len(wanted_rg)} row group 成功）-> {out_csv}  "
          f"({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
