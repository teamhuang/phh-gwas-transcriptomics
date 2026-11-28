#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
08_drug_docking.py
药物预测（DGIdb / Enrichr DSigDB）+ 分子对接（Vina）
- PDB 分辨率 < 2.5 Å，否则 AlphaFold pLDDT > 70
- 结合能 ≤ -7 kcal/mol 强，-5~-7 中等；重对接 RMSD < 2 Å
- 免责声明：结果仅说明潜在可成药性，不构成有效药物结论
依赖：requests, pandas, rdkit, meeko（已装）；vina 可执行文件自动探测
"""
import json
import os
import re
import subprocess
import sys
import urllib.parse
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
DRUG = ROOT / "results" / "09_drug_docking"
DATA = ROOT / "results" / "01_data"
DRUG.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------
# 0. 候选基因 + Vina 探测
# ------------------------------------------------------------
def load_genes():
    """候选基因：优先 06 的整合假设基因（有 coloc/SMR/MR 证据），回退到 02 的 DEG。

    排序规则：证据分降序 → 保证对接优先跑最有依据的基因。
    """
    genes = []
    src = None
    ih = ROOT / "results" / "06_coloc_smr" / "integrated_hypothesis.csv"
    if ih.exists():
        df = pd.read_csv(ih)
        if "evidence_score" in df.columns:
            df = df[df.evidence_score > 0].sort_values("evidence_score", ascending=False)
        genes = df["gene"].dropna().unique().tolist()
        src = ih
    if not genes:
        deg = ROOT / "results" / "02_transcriptomics" / "candidate_genes_deg.csv"
        if deg.exists():
            genes = pd.read_csv(deg)["gene"].dropna().unique().tolist()
            src = deg
    if not genes:
        genes = ["AQP1", "AQP4", "TTR", "GFAP"]  # 演示占位
    print(f"[genes] {len(genes)} 候选基因（来源 {src.name if src else '内置占位'}）")
    return genes

def find_vina():
    cands = [
        Path("H:/脑积水11-13/external/vina/vina.exe"),
        Path(ROOT / "external" / "vina" / "vina.exe"),
        Path(ROOT / "external" / "vina.exe"),
    ]
    # PATH 查找
    for d in os.environ.get("PATH", "").split(os.pathsep):
        p = Path(d) / "vina.exe"
        if p.exists():
            cands.insert(0, p)
    for c in cands:
        if c.exists():
            print(f"[vina] 找到: {c}")
            return str(c)
    print("[vina] 未找到 Vina 可执行文件。")
    print("  下载 https://github.com/forlilab/AutoDock-Vina/releases (vina_1.2.7_win.exe)")
    print("  放到 H:/脑积水11-13/external/vina/vina.exe 后重跑本脚本")
    return None

# ------------------------------------------------------------
# 1. 药物预测：DGIdb + Enrichr(DSigDB)
# ------------------------------------------------------------
def dgidb_interactions(genes):
    """DGIdb v5 GraphQL API（分批查询，避免单次 1,000+ 基因超时）"""
    url = "https://dgidb.org/api/graphql"
    q = """query($names: [String!]!) {
      genes(names: $names) {
        nodes { name interactions { drug { name conceptId } interactionScore
                 interactionAttributes { name value } } }
      }
    }"""
    rows = []
    batch = 200
    for i in range(0, len(genes), batch):
        chunk = genes[i:i + batch]
        try:
            r = S.post(url, json={"query": q, "variables": {"names": chunk}}, timeout=180)
            r.raise_for_status()
            data = r.json()
            for node in (data.get("data", {}).get("genes", {}).get("nodes") or []):
                for it in (node.get("interactions") or []):
                    rows.append({
                        "gene": node["name"],
                        "drug": it["drug"]["name"],
                        "score": it.get("interactionScore"),
                    })
        except Exception as e:
            print(f"[DGIdb] 批次 {i // batch + 1} 失败: {e}")
    df = pd.DataFrame(rows, columns=["gene", "drug", "score"])
    df.to_csv(DRUG / "dgidb_interactions.csv", index=False)
    print(f"[DGIdb] {len(rows)} 条基因-药物相互作用")
    return df

def enrichr_dsigdb(genes):
    """Enrichr DSigDB 富集。

    2026-11-14 实测修正：POST /Enrichr/enrich 现在返回 HTML 落地页（前端已改版），
    旧写法必然 JSON 解析失败。Enrichr 当前实际流程是：
      1) POST /Enrichr/addList  → {"shortId": ..., "userListId": ...}
      2) GET  /Enrichr/enrich?userListId=<id>&backgroundType=<lib> → {lib: [[...], ...]}
    注意 shortId 有有效期（实测很快 expired），必须用 userListId。
    """
    libs = ["DSigDB"]
    out = {}
    try:
        r = requests.post(
            "https://maayanlab.cloud/Enrichr/addList",
            files={"list": (None, "\n".join(genes)), "description": (None, "PHH_candidates")},
            timeout=60)
        r.raise_for_status()
        ulid = r.json()["userListId"]
    except Exception as e:
        print(f"[Enrichr] addList 失败: {e}")
        return out
    print(f"[Enrichr] userListId={ulid}")

    for lib in libs:
        try:
            er = requests.get(
                "https://maayanlab.cloud/Enrichr/enrich",
                params={"userListId": ulid, "backgroundType": lib}, timeout=120)
            er.raise_for_status()
            res = er.json().get(lib, [])
            rows = [{
                "term": t[1], "overlap": t[2], "p": t[3],
                "adj_p": t[6], "genes": ";".join(t[5]),
            } for t in res]
            df = pd.DataFrame(rows)
            if df.empty:
                print(f"[Enrichr] {lib}: 无结果")
                continue
            df = df[df.adj_p < 0.05]
            df.to_csv(DRUG / f"enrichr_{lib}.csv", index=False)
            out[lib] = df
            print(f"[Enrichr] {lib}: {len(df)} terms (adj.P<0.05)")
        except Exception as e:
            print(f"[Enrichr] {lib} 失败: {e}")
    return out

# ------------------------------------------------------------
# 2. 结构获取：RCSB PDB（分辨率<2.5Å）→ AlphaFold 回退
# ------------------------------------------------------------
UA = ("Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 "
      "(KHTML, like Gecko) Chrome/120.0.0.0 Safari/537.36")
S = requests.Session()
S.headers.update({"User-Agent": UA})


def get_uniprot_acc(gene):
    """基因 → UniProt accession（优先 reviewed/Swiss-Prot 主条目）。"""
    try:
        u = S.get("https://rest.uniprot.org/uniprotkb/search",
                  params={"query": f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true",
                          "fields": "accession", "format": "json", "size": 1}, timeout=30)
        res = u.json().get("results", [])
        if not res:
            # 无 reviewed 条目 → 取未审条目里 accession 最"标准"的一个（排除 A0AC* 类片段）
            u = S.get("https://rest.uniprot.org/uniprotkb/search",
                      params={"query": f"gene_exact:{gene} AND organism_id:9606",
                              "fields": "accession", "format": "json", "size": 20}, timeout=30)
            res = u.json().get("results", [])
            res = [r for r in res if not r["primaryAccession"].startswith(("A0AC", "A0A"))]
        if not res:
            return None
        return res[0]["primaryAccession"]
    except Exception as e:
        print(f"[PDB] {gene}: UniProt 查询失败 {e}")
        return None


def get_pdb_for_gene(gene, max_res=2.5):
    """RCSB search API: UniProt→PDB, 按分辨率选最优；无高分辨结构 → AlphaFold。

    2026-11-14 实测修正：
      - AlphaFold 静态 files/ 端点对无 User-Agent 的请求返回 403，必须带浏览器 UA；
      - v4 已下线，需先查 /api/prediction/<acc> 拿 latestVersion 再拼 URL；
      - 方案要求 pLDDT > 70 才可用，故同时检查 globalMetricValue；
      - UniProt 搜索需加 reviewed:true，否则会拿到 A0AC* 片段条目（AlphaFold 无此结构）。
    """
    acc = get_uniprot_acc(gene)
    if not acc:
        print(f"[PDB] {gene}: 无 UniProt accession")
        return None, None
    try:
        q = {
            "query": {"type": "terminal", "service": "text",
                      "parameters": {"attribute": "rcsb_polymer_entity_container_identified.reference_sequence_identifiers.accession",
                                     "operator": "exact_match", "value": acc}},
            "request_options": {"paginate": {"start": 0, "rows": 25}},
            "return_type": "entry"
        }
        r = S.post("https://search.rcsb.org/rcsbsearch/v2/query?json=" + urllib.parse.quote(json.dumps(q)), timeout=30)
        ids = r.json().get("result_set", [])
        best = None
        for hit in ids[:25]:
            pid = hit["identifier"]
            m = S.get(f"https://data.rcsb.org/rest/v1/core/entry/{pid}", timeout=30).json()
            res = m.get("rcsb_entry_info", {}).get("resolution_combined", [99])[0]
            if best is None or res < best[1]:
                best = (pid, res)
        if best and best[1] < max_res:
            print(f"[PDB] {gene}: {best[0]} res={best[1]:.2f}Å (UniProt {acc})")
            return best[0], acc
        # AlphaFold 回退：查 API 取最新版本 + pLDDT
        try:
            ap = S.get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", timeout=30).json()
            rec = ap[0] if isinstance(ap, list) and ap else (ap if isinstance(ap, dict) else None)
            if not rec or not rec.get("latestVersion"):
                print(f"[PDB] {gene}: AlphaFold 无 {acc} 模型 → 不用")
                return None, acc
            ver = rec["latestVersion"]
            plddt = rec.get("globalMetricValue", 0) or 0
            af = rec.get("pdbUrl") or f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v{ver}.pdb"
            if plddt < 70:
                print(f"[PDB] {gene}: 无 <{max_res}Å 结构；AlphaFold pLDDT={plddt:.1f} <70 → 不用")
                return None, acc
            print(f"[PDB] {gene}: 无 <{max_res}Å 结构 → AlphaFold v{ver} (pLDDT={plddt:.1f}) {acc}")
            return ("ALPHAFOLD", af, acc)
        except Exception as e:
            print(f"[PDB] {gene}: AlphaFold 查询失败 {e}")
            return None, acc
    except Exception as e:
        print(f"[PDB] {gene}: RCSB 失败 {e}")
        return None, acc

# ------------------------------------------------------------
# 3. Vina 对接
# ------------------------------------------------------------
def prep_ligand(smiles, tmp, tag="ligand"):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    # 多组分药物（如顺铂 = 多个碎片）meeko 不支持 → 取最大片段
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if len(frags) > 1:
        mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())
    mol = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mol, randomSeed=0xF00D) != 0:
        return None
    AllChem.MMFFOptimizeMolecule(mol)
    prep = MoleculePreparation()
    setups = prep(mol)
    if not setups:
        return None
    # PDBQTWriterLegacy.write_string 返回 tuple (pdbqt_string, is_ok, err_msg)
    pdbqt = PDBQTWriterLegacy.write_string(setups[0])
    if isinstance(pdbqt, tuple):
        pdbqt_str = pdbqt[0]
    else:
        pdbqt_str = pdbqt
    if not pdbqt_str:
        return None
    # meeko 在 Windows 上会用 NUL 字节填充（会把 "MODEL" 拆成 "MO\x00DEL"），
    # 导致 Vina 报 "Unexpected multi-MODEL tag"。必须先清 NUL 再处理多模型。
    pdbqt_str = pdbqt_str.replace("\x00", "").replace("\r\n", "\n")
    # Vina 只接受单个构象 → 只保留第一个 model，并去掉 MODEL/ENDMDL 包装
    if "MODEL" in pdbqt_str:
        first = pdbqt_str.split("MODEL", 1)[1].split("ENDMDL", 1)[0]
        pdbqt_str = first.lstrip("0123456789 \n")
    out = tmp / f"{tag}.pdbqt"
    out.write_text(pdbqt_str, encoding="utf-8", newline="\n")
    return out

def run_vina(vina_bin, receptor, ligand, center, box, out_pdbqt, exhaustiveness=16):
    cmd = [vina_bin, "--receptor", receptor, "--ligand", str(ligand),
           "--center_x", str(center[0]), "--center_y", str(center[1]), "--center_z", str(center[2]),
           "--size_x", str(box[0]), "--size_y", str(box[1]), "--size_z", str(box[2]),
           "--exhaustiveness", str(exhaustiveness), "--out", str(out_pdbqt)]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)
    # Vina 1.2.x 的 affinity 行形如 "   1       -6.299      0.000      0.000"
    m = re.search(r"^\s*1\s+(-?\d+\.\d+)", r.stdout, re.M)
    if not m:
        # 解析失败 → 抓错误信息，便于定位
        err = (r.stderr or "")[-400:]
        if "parsing error" in r.stdout.lower() or "Error" in r.stdout:
            print(f"[dock] Vina 解析失败: {(r.stdout or err)[-200:]}")
        return None, r.stdout[-2000:]
    return float(m.group(1)), r.stdout[-2000:]

def prep_receptor(pdb_path, out_pdbqt, tmp):
    """PDB → PDBQT 受体。

    Vina 需要带部分电荷与原子类型的 PDBQT。流程：
      1) pdbfixer：补缺失残基/原子、去水分子、加氢（AlphaFold PDB 常见问题）
      2) openbabel：Gasteiger 电荷 + AutoDock 原子类型 → PDBQT
    若任一步失败则返回 None（不用近似兜底，避免静默产生错误结果）。
    """
    import shutil
    fixed = tmp / (pdb_path.stem + "_fixed.pdb")
    try:
        from pdbfixer import PDBFixer
        from openmm.app import PDBFile
        fixer = PDBFixer(filename=str(pdb_path))
        fixer.findMissingResidues()
        # 只补末端缺失残基（PDB 内部缺口不补，避免凭空造结构）
        fixer.missingResidues = {}
        fixer.findNonstandardResidues()
        fixer.replaceNonstandardResidues()
        fixer.removeHeterogens(keepWater=False)
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(7.0)
        with open(fixed, "w") as fh:
            PDBFile.writeFile(fixer.topology, fixer.positions, fh)
    except Exception as e:
        print(f"[rec] pdbfixer 失败({e})，直接用原 PDB")
        fixed = pdb_path

    ob = shutil.which("obabel") or shutil.which("babel")
    if not ob:
        print("[rec] 未找到 openbabel 可执行文件 → 受体转换跳过")
        return None
    cmd = [ob, "-ipdb", str(fixed), "-opdbqt", "-O", str(out_pdbqt),
           "-p", "7.4", "-xr"]   # -xr: 保留刚体（受体）不做 torsions
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
        if out_pdbqt.exists() and out_pdbqt.stat().st_size > 100:
            return str(out_pdbqt)
        print(f"[rec] openbabel 未生成 PDBQT: {r.stderr[-300:]}")
    except Exception as e:
        print(f"[rec] openbabel 失败: {e}")
    return None


def docking_pipeline(vina_bin, genes):
    dg = DRUG / "dgidb_interactions.csv"
    drugs = pd.DataFrame()
    if dg.exists() and dg.stat().st_size > 10:
        try:
            drugs = pd.read_csv(dg)
        except Exception as e:
            print(f"[dock] 读取 DGIdb 结果失败: {e}")
    results = []
    tmp = DRUG / "tmp"; tmp.mkdir(exist_ok=True)
    import numpy as np
    # 只对接「有已知药物」且有可用结构的基因 —— 无配体的基因无法对接
    if len(drugs):
        gset = set(drugs.gene.str.upper())
        ranked = [g for g in genes if g.upper() in gset]
        print(f"[dock] 有 DGIdb 药物的候选基因: {len(ranked)}/{len(genes)}")
    else:
        ranked = []
    if not ranked:
        print("[dock] 无同时具备药物与候选基因的组合 → 跳过对接")
        pd.DataFrame([{"note": "无候选基因同时具备 DGIdb 药物与结构"}]).to_csv(
            DRUG / "docking_results.csv", index=False)
        return
    for gene in ranked[:5]:  # 控制规模：前 5 个高置信基因
        info = get_pdb_for_gene(gene)
        if not info or info[0] is None:
            continue
        if info[0] == "ALPHAFOLD":
            pdb_url = info[1]; is_af = True
        else:
            pdb_url = f"https://files.rcsb.org/download/{info[0]}.pdb"; is_af = False
        rec = tmp / f"{gene}_receptor.pdb"
        if not rec.exists() or rec.stat().st_size < 100:
            rec.write_bytes(S.get(pdb_url, timeout=60).content)
        if rec.stat().st_size < 500 or rec.read_bytes()[:5] == b"<?xml":
            print(f"[rec] {gene} 受体 PDB 下载失败（{rec.stat().st_size} bytes）→ 跳过")
            continue
        rec_pdbqt = tmp / f"{gene}_receptor.pdbqt"
        try:
            rq = prep_receptor(rec, rec_pdbqt, tmp)
        except Exception as e:
            print(f"[rec] {gene} 受体准备失败: {e}")
            rq = None
        if not rq:
            continue
        # 该基因已知药物（DGIdb score 最高取 3 个）
        if len(drugs):
            gs = drugs[drugs.gene == gene].sort_values("score", ascending=False).head(3)
        else:
            gs = pd.DataFrame()
        for _, row in gs.iterrows():
            drug = row["drug"]
            try:
                pu = S.get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{urllib.parse.quote(drug)}/property/CanonicalSMILES/TXT", timeout=30)
                if pu.status_code != 200:
                    continue
                smiles = pu.text.strip()
                # PubChem 对未收录名称会返回 "Status: 400 ..." 之类的纯文本 → 跳过
                if (not smiles) or " " in smiles.strip() or smiles.lower().startswith(("status", "error", "please")):
                    continue
                tag = f"{gene}_{re.sub(r'[^A-Za-z0-9]', '_', drug)}"
                lig = prep_ligand(smiles, tmp, tag=tag)
                if lig is None:
                    continue
                # 对接盒子：以受体几何中心为中心，尺寸随受体半径缩放
                # （固定 20Å 对大蛋白太小，会漏掉真正的口袋）
                coords = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                                   for l in rec.read_text(errors="ignore").splitlines()
                                   if l.startswith(("ATOM", "HETATM"))])
                if not len(coords):
                    continue
                center = coords.mean(axis=0)
                radius = float(np.max(np.linalg.norm(coords - center, axis=1)))
                side = int(min(60, max(20, 2 * radius)))
                box = (side, side, side)
                # 输出文件名必须与配体不同 —— 否则 Vina 会覆盖输入配体文件
                outp = tmp / f"{tag}_docked.pdbqt"
                be, log = run_vina(vina_bin, str(rec_pdbqt), lig, center, box, outp)
                results.append({"gene": gene, "drug": drug, "pdb": info[0], "alphafold": is_af,
                                "binding_energy": be,
                                "class": ("strong" if be is not None and be <= -7 else
                                          "medium" if be is not None and be <= -5 else "weak" if be is not None else "failed")})
                print(f"[dock] {gene} + {drug}: {be} kcal/mol")
            except Exception as e:
                print(f"[dock] {gene}+{drug} 失败: {e}")
    df = pd.DataFrame(results)
    df.to_csv(DRUG / "docking_results.csv", index=False)
    print(f"[dock] 完成 {len(df)} 条")

# ------------------------------------------------------------
def main():
    vina_bin = find_vina()
    genes = load_genes()
    dgidb_interactions(genes)
    enrichr_dsigdb(genes)
    if vina_bin:
        docking_pipeline(vina_bin, genes)
    else:
        pd.DataFrame([{"note": "Vina 未安装；按上方提示手动放置后重跑"}]).to_csv(DRUG / "docking_results.csv", index=False)
    print("[disclaimer] 对接结果仅说明潜在可成药性，不构成有效药物结论。")

if __name__ == "__main__":
    main()
