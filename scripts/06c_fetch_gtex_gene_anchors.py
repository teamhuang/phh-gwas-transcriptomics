#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
06c_fetch_gtex_gene_anchors.py
抓取 23 个目标基因在 **GRCh38** 上的染色体 + TSS 位置，写入
results/01_data/eqtlcat_brain/gtex_v10_gene_anchors_grch38.csv

为什么必须用 GRCh38：
  eQTL Catalogue 的 *.all.parquet 是 **GRCh38**，而 eQTLGen 是 GRCh37。
  之前提取器用 eQTLGen 的 GRCh37 位置窗口去筛 parquet 的 row group，
  跨基因组版本的坐标偏移（中位 371 kb、最大 2.87 Mb，见 09b）会漏掉整段
  row group → 真实丢失变异。
  本脚本提供与 parquet **同一版本**的 TSS，用作 row group 选择依据。

数据源：**Ensembl REST lookup/id（GRCh38）**，全部基因统一走这一条路径。

  ⚠ 不要用本地 GTEx lite .epi 的 TSS：实测 .epi 里的坐标是 **GRCh37**，
  与 eQTL Catalogue 的 GRCh38 parquet 差一个固定偏移
  （chr22 = −396,007 bp；chr16 = −33,898 bp），用 .epi 选 row group 会
  重蹈「跨基因组版本位置筛选」的覆辙。
  （GTEx v8 的 .egenes.txt.gz 里的 gene_start/gene_end 才是 GRCh38，
   可作交叉校验。）

TSS 定义：strand '+' 取 gene_start，strand '-' 取 gene_end。

输出列：gene_symbol, ensembl_gene_id, chrom, tss_grch38, strand, gene_start_grch38,
      gene_end_grch38, source
"""
import csv
import json
import os
import sys
import time
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "01_data", "eqtlcat_brain",
                   "gtex_v10_gene_anchors_grch38.csv")
EPI = os.path.join(ROOT, "results", "01_data", "GTEx_lite",
                   "GTEx_V8_cis_eqtl_summary_lite", "eQTL_besd_lite",
                   "Brain_Cortex.lite.epi")
MAP = os.path.join(ROOT, "results", "01_data", "eQTLGen_probe_symbol_map.csv")

TARGET_SYMBOLS = [
    "ADAT1", "ANKRD54", "BCAR1", "C22ORF23", "CDC42EP1", "CFDP1", "EIF3L",
    "GCAT", "GGA1", "GNA12", "H1F0", "LGALS1", "LGALS2", "LIMCH1", "MICALL1",
    "NOL12", "PICK1", "RP11-252K23.2", "RP11-77K12.3", "TOMM22", "TRIOBP",
    "Z83844.1", "ZFP1",
]


def sym2ens():
    m = {}
    with open(MAP, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            m.setdefault(r["gene_symbol"].upper(), r["probeID"])
    return m


def ensembl_by_symbol(sym):
    """Ensembl REST lookup/symbol —— 用于 eQTLGen 里 ENSG 已被撤销的基因。

    NOL12：eQTLGen 用 ENSG00000256872（已撤销，Ensembl lookup 返回 HTTP 400），
    现行 ID 为 ENSG00000273899。
    """
    url = (f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{sym}"
           f"?content-type=application/json")
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=60) as resp:
                v = json.load(resp)
            if v and v.get("id"):
                return v["id"]
        except Exception as e:
            print(f"  symbol {sym} 第 {attempt+1} 次失败: {type(e).__name__}: {e}",
                  file=sys.stderr)
            time.sleep(3 * (attempt + 1))
    return None


def ensembl_lookup(ens_id):
    """Ensembl REST → GRCh38 坐标。返回 dict 或 None。"""
    url = (f"https://rest.ensembl.org/lookup/id/{ens_id}"
           f"?content-type=application/json")
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=60) as resp:
                v = json.load(resp)
            if v and v.get("seq_region_name"):
                return {
                    "chrom": str(v["seq_region_name"]),
                    "gene_start": int(v["start"]),
                    "gene_end": int(v["end"]),
                    "strand": "-" if str(v.get("strand")) == "-1" else "+",
                    "display_name": v.get("display_name", ""),
                }
        except Exception as e:
            print(f"  {ens_id} 第 {attempt+1} 次失败: {type(e).__name__}: {e}",
                  file=sys.stderr)
            time.sleep(3 * (attempt + 1))
    return None


def epi_lookup():
    """已弃用：本地 GTEx lite .epi 的 TSS 是 GRCh37，不能用于选 parquet row group。

    保留函数仅作为「不要再用它的来源标记」说明。真正的坐标一律走 Ensembl REST。
    """
    return {}


def main():
    s2e = sym2ens()
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    rows = []
    missing = []
    for sym in TARGET_SYMBOLS:
        ens = s2e.get(sym)
        v = ensembl_lookup(ens) if ens else None
        if v is None:
            # eQTLGen 的 ENSG 可能已撤销 → 按 symbol 重查现行 ID
            ens2 = ensembl_by_symbol(sym)
            if ens2:
                print(f"  {sym}: eQTLGen ENSG {ens} 已撤销，改用现行 {ens2}")
                ens = ens2
                v = ensembl_lookup(ens)
        if v is None:
            missing.append((sym, f"Ensembl lookup failed for {ens}"))
            continue
        strand = v["strand"]
        tss = v["gene_start"] if strand == "+" else v["gene_end"]
        rec = {"chrom": v["chrom"], "tss": tss, "strand": strand,
               "gene_start": v["gene_start"], "gene_end": v["gene_end"]}
        rows.append({
            "gene_symbol": sym,
            "ensembl_gene_id": ens,
            "chrom": rec["chrom"],
            "tss_grch38": rec["tss"],
            "strand": rec["strand"],
            "gene_start_grch38": rec["gene_start"],
            "gene_end_grch38": rec["gene_end"],
            "source": "Ensembl_REST_GRCh38",
        })
        print(f"  {sym:18s} {ens} chr{rec['chrom']} TSS={rec['tss']:,} "
              f"(strand {strand})")

    if missing:
        print("缺失:", missing, file=sys.stderr)

    cols = ["gene_symbol", "ensembl_gene_id", "chrom", "tss_grch38", "strand",
            "gene_start_grch38", "gene_end_grch38", "source"]
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print(f"\n写出 {len(rows)} / {len(TARGET_SYMBOLS)} 个基因 -> {OUT}")
    if len(rows) != len(TARGET_SYMBOLS):
        sys.exit(1)


if __name__ == "__main__":
    main()
