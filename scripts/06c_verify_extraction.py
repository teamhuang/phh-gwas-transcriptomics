#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
临时：核验 GRCh38 row-group 重提取的结果。
对比 backup（prechr_only，旧版用 GRCh37 位置窗口筛选）与新结果：
  1) 行数、rsID 数、按基因计数
  2) 新结果是否严格包含旧结果（row-level superset）
  3) 每个基因的 top eQTL（min p）是否变化
  4) 与「读全 chr16+chr22 全部 row group」的 ground truth 逐一核对
     （results/01_data/_tmp_loss_diag.json 的 true_variant_counts）
输出 JSON + 摘要。
"""
import csv, json, os, sys
from collections import defaultdict

ROOT = "H:/脑积水11-13"
NEW = os.path.join(ROOT, "results/01_data/eqtlcat_brain")
OLD = os.path.join(ROOT, "results/01_data/eqtlcat_brain_prechr_only")

QTD = ["QTD000146", "QTD000151", "QTD000156", "QTD000161", "QTD000166",
       "QTD000171", "QTD000176", "QTD000181", "QTD000186", "QTD000191",
       "QTD000196", "QTD000201", "QTD000206"]

KEY = ("molecular_trait_id", "rsid", "pvalue", "beta", "se")


def load(path):
    """返回 (rows_set_of_key, by_gene_top, by_gene_count, by_gene_rsids)"""
    keys = set()
    top = {}
    cnt = defaultdict(int)
    rsids = defaultdict(set)
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            k = tuple(r[c] for c in KEY)
            keys.add(k)
            g = r["gene_symbol"]
            cnt[g] += 1
            rsids[g].add(r["rsid"])
            try:
                p = float(r["pvalue"])
            except (TypeError, ValueError):
                continue
            if g not in top or p < top[g][1]:
                top[g] = (r["rsid"], p)
    return keys, top, cnt, rsids


def main():
    out = {"tissues": {}, "summary": {}}
    tot_old = tot_new = 0
    tot_gained = 0
    tot_top_changed = 0
    tot_not_superset = 0
    missing_files = []

    # ground truth（读全 chr16+chr22 全部 row group 的结果）
    truth = {}
    tp = os.path.join(ROOT, "results/01_data/_tmp_loss_diag.json")
    if os.path.exists(tp):
        truth = json.load(open(tp, encoding="utf-8")).get("true_variant_counts", {})
    gt_checked = gt_ok = gt_short = 0

    for q in QTD:
        npath = os.path.join(NEW, f"{q}.csv")
        opath = os.path.join(OLD, f"{q}.csv")
        if not (os.path.exists(npath) and os.path.exists(opath)):
            missing_files.append(q)
            continue
        ok, otop, ocnt, ors = load(opath)
        nk, ntop, ncnt, nrs = load(npath)
        gained = nk - ok
        lost = ok - nk
        top_changed = []
        for g in sorted(set(otop) | set(ntop)):
            a = otop.get(g)
            b = ntop.get(g)
            if a != b:
                top_changed.append({"gene": g, "old": a, "new": b})
        gained_rs = {g: len(nrs[g] - ors.get(g, set())) for g in nrs}
        # ground truth 核对：truth 只在 cortex（QTD000171）实测过
        # ——那是「读全 chr16+chr22 全部 row group」的计数；
        # 其他脑区的真值不同（各组织变异集不同），不能套用。
        gt = {}
        if q == "QTD000171":
            for g in sorted(nrs):
                if g in truth:
                    gt[g] = {"truth": truth[g], "new": len(nrs[g]),
                             "status": "OK" if len(nrs[g]) >= truth[g] else "SHORT"}
                    gt_checked += 1
                    if gt[g]["status"] == "OK":
                        gt_ok += 1
                    else:
                        gt_short += 1
        t = {
            "old_rows": sum(ocnt.values()),
            "new_rows": sum(ncnt.values()),
            "old_rsids": sum(len(v) for v in ors.values()),
            "new_rsids": sum(len(v) for v in nrs.values()),
            "n_gained_rows": len(gained),
            "n_lost_rows": len(lost),
            "n_genes": len(ncnt),
            "top_changed_genes": top_changed,
            "gained_rsids_per_gene": gained_rs,
            "ground_truth_check": gt,
        }
        out["tissues"][q] = t
        tot_old += t["old_rows"]
        tot_new += t["new_rows"]
        tot_gained += len(gained)
        tot_top_changed += len(top_changed)
        tot_not_superset += len(lost)
        print(f"{q}: old={t['old_rows']:,} new={t['new_rows']:,} "
              f"(+{t['new_rows']-t['old_rows']:,}) gained_rows={len(gained):,} "
              f"lost_rows={len(lost):,} top_changed={len(top_changed)}"
              + (f"  gt_ok={sum(1 for v in gt.values() if v['status']=='OK')}"
                 f"/{len(gt)}" if gt else ""))

    out["summary"] = {
        "n_tissues_compared": len(out["tissues"]),
        "missing_files": missing_files,
        "total_old_rows": tot_old,
        "total_new_rows": tot_new,
        "total_gained_rows": tot_gained,
        "total_lost_rows": tot_not_superset,
        "total_top_changed": tot_top_changed,
        "ground_truth_genes_checked": gt_checked,
        "ground_truth_ok": gt_ok,
        "ground_truth_short": gt_short,
    }
    print("\n== 汇总 ==")
    print(json.dumps(out["summary"], indent=2, ensure_ascii=False))
    if missing_files:
        print("缺失文件（尚未重提取或旧版缺失）:", missing_files)
    p = os.path.join(ROOT, "results/01_data/_tmp_reextract_verify.json")
    json.dump(out, open(p, "w", encoding="utf-8"), indent=2, ensure_ascii=False)
    print("->", p)


if __name__ == "__main__":
    main()
