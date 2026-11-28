# PHH 整合生信分析（MR 主线 + 转录组 + 单细胞）

出血性脑积水（Post-hemorrhagic Hydrocephalus）纯生信研究框架。
**结论定位：假设生成**——纯计算研究，无实验验证，所有证据为计算层面的交叉验证。

## 环境（本机已验证）

| 组件 | 版本/路径 |
|---|---|
| R | 4.6.1 UCRT，`R_LIBS_USER=D:/R/library` |
| Python | 3.10.5（D:/Python），rdkit + meeko + openbabel-wheel + pdbfixer 已装 |
| SMR | `external/smr-1.3.1-win-x86_64/smr-1.3.1-win.exe`（已验证可运行） |
| Vina | `external/vina/vina.exe`（v1.2.7，已验证可运行） |
| TwoSampleMR | 0.7.14 | coloc 5.2.3 | MRPRESSO / colocboost / susieR 已装 |
| org.Mm.eg.db | 已装（07 小鼠→人同源映射用） |

## 运行

```bash
export R_LIBS_USER="D:/R/library"
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" scripts/run_all.R all
# 或分阶段: download / prepare_gwas / transcriptomics / wgcna / ml / mr / mr_prepare_reverse / mr_reverse / coloc / coloc_summary / brain_anchors / brain_extract / brain_eQtl / brain_validation / singlecell / confounder_download / confounder / iv_positions / grch_offset / drug / report / report_check
# prepare_gwas = 01b：从 FinnGen .gz 生成 .tsv / .min.smr.tsv（05/05b/06 的前置；幂等）
# coloc_summary = 只重跑 SMR 汇总+整合（不重跑 SMR，秒级）
# mr_prepare_reverse = 提取 BESD 全量 eQTL 汇总统计（首次约 20 分钟 / 14.3 GB，之后幂等跳过）
# mr_reverse = 反向 MR（疾病 → 基因表达）
# brain_anchors = 抓 GRCh38 基因 TSS（Ensembl REST，约 1 分钟；brain_extract 的前置）
# brain_extract = 逐脑区远程提取 eQTL Catalogue 全量统计（约 25–35 分钟/区；已有文件自动跳过）
# brain_eQtl = 抽 eQTLGen 全量记录作「全血·未筛选」基线（约 5 分钟）
# brain_validation = 脑区方向性复制 + 共定位复核（约 5 分钟）
# confounder_download = 下载 17 个混杂表型（13 GB / 约 60 分钟；幂等，经 Git bash 运行）
# confounder = IV 混杂关联检验（09）
# iv_positions = 生成 IV SNP 的 GRCh37 位置表（09c，扫 14 GB 全量统计，约 25 分钟；grch_offset 的前置）
# grch_offset = GRCh37→GRCh38 位置偏移审计（09b，约 25 分钟）
# report_check = 报告结构一致性检查（10b，秒级）：表格列数/空单元格/章节顺序/关键数字 → 退出码非 0 即失败
```

### IV 混杂关联检验（09，PhenoScanner 的本地替代）

PhenoScanner 主机在本机不可达（curl 全部端点返回 `000`，WebFetch 返回 `502`），且其 API 需注册 token。
替代方案用 **FinnGen R12 汇总统计**——与本项目结局完全同源、同祖源（芬兰人群）、同一基因组版本
（GRCh38），按 **rsID 精确匹配**（比跨数据库的位置匹配可靠；实测 eQTLGen=GRCh37 与 FinnGen=GRCh38
的偏移中位数 371 kb、最大 2.87 Mb，见下方「基因组版本偏移」）。

```bash
# 1) 下载 17 个混杂表型（幂等：已存在则跳过；约 14 GB，单文件 ~3.5 分钟）
bash scripts/09_confounder_download.sh 4

# 2) 逐 IV × 混杂表型做关联检验（rsID 精确匹配 + 等位基因方向对齐）
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" scripts/09_confounder_check.R
```

产出（`results/09_confounder/`）：`confounder_iv_assoc.csv`（含 `dir_conf_vs_disease` /
`dir_conf_vs_exposure` 方向判定）、`confounder_snp_summary.csv`、`confounder_gene_summary.csv`、
`confounder_flagged_genes.csv`、`confounder_by_trait.csv`、`confounder_summary.csv`、
`confounder_direction_stability.csv`（折叠到 gene×SNP×trait 的方向稳定性）、
`confounder_shared_snp_direction.csv`（共享 SNP 的方向是否随基因归属翻转）。

**受检范围**：只检验**正向 MR 的 cis-eQTL IV**（364 个 SNP）。反向 MR 的 IV 是疾病位点本身
（5 个 SNP），它与任何混杂表型的关联按构造存在，纳入只会制造假阳性。

> **解读边界（已按方向稳定性检验修订）**：IV 与混杂表型显著关联 ≠ 混杂解释了 MR 效应。
> 方向性混杂证据要求「混杂 beta 与疾病 beta 反向」在**多个疾病结局上稳定成立**。
> 实测（`confounder_direction_stability.csv`）：140 行显著关联折叠到 (gene, SNP, 表型) 层面后
> 只有 **28 个独立单元**（5 个疾病结局是伪重复，不是 5 份证据）；其中方向跨结局一致的仅
> **8/28**，**20/28 随结局翻转**（混杂 beta 固定、疾病 beta 变号；ich 的 |beta| 中位仅 0.024，
> 是最弱的结局）。方向一致的 8 个单元里，**3 个反向、5 个同向**：
> - **反向**（可作方向性混杂证据）：**RP11-252K23.2** / rs11149831 × {antihypertensive, chd,
>   myocardial_infarction} —— 3 个混杂表型各在 5/5 个疾病结局上全部反向；
> - **同向**（不支持混杂解释）：LYZ / rs10161362 × {hypertension, antihypertensive}、
>   EDN3 / rs259963 × {hypertension, antihypertensive}、MLKL / rs6564926 × bmi。
>
> → **方向性混杂证据只落在 RP11-252K23.2 这一个关键基因上**；CFDP1、BCAR1、H1F0、TRIOBP
> 的方向随结局翻转，不能作方向性证据。
> 另：同一 (SNP, 表型) 被多基因共享时，「混杂 vs 暴露」的方向判定会**随基因归属翻转**
> （rs1003689/BMI：对 H1F0 暴露 beta=+0.334、对 TRIOBP=−0.232，方向相反），
> 故该轴**无法独立于基因做混杂判定**。

### 基因组版本偏移审计（09b，GRCh37 → GRCh38）

本项目多处跨库比对（eQTLGen 暴露 vs FinnGen 结局/混杂表型；eQTL Catalogue 脑区 eQTL vs
eQTLGen 全血 eQTL）。eQTLGen 为 **GRCh37**，FinnGen R12 与 eQTL Catalogue 均为 **GRCh38**，
同一 rsID 在两个版本间的坐标不同。此前文档中的「chr16 差 34 kb、chr22 差 396 kb」
**只来自那两个共享位点，不是全局上界**。

```bash
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" scripts/09b_grch_offset_audit.R
```

实测（367 个 IV SNP，按 rsID 精确匹配，染色体编号全部一致）：

| 指标 | 值 |
|---|---|
| 绝对偏移中位 | **370,684 bp** |
| p90 / p99 | 675,277 / 2,614,916 bp |
| **最大偏移** | **2,865,122 bp（≈2.87 Mb）** |
| 需 >500 kb 位移 | **54 / 367** |
| 需 >1.5 Mb 位移 | **13 / 367** |
| 位置窗口安全下界 | **≥ ±3 Mb** |

产出：`results/01_data/iv_snp_grch37_grch38_offsets.csv`、`results/09_confounder/grch_offset_summary.csv`、
`grch_offset_distribution.csv`、`grch_offset_by_chromosome.csv`。

**结论**：所有跨数据库匹配**一律按 rsID 精确匹配**，不使用位置窗口；如必须用坐标，窗口需 ≥ ±3 Mb。
（此前 ±700 kb 的做法会漏掉 54/367 个 IV SNP。）该审计已作为 §3.7 写入最终报告。

### 脑组织 eQTL 验证（06c，脑区 eQTL 独立复核）

```bash
# 1) 先抓 GRCh38 基因锚点（row group 选择的坐标系依据；约 1 分钟）
python scripts/06c_fetch_gtex_gene_anchors.py

# 2) 逐脑区从 eQTL Catalogue 远程提取（GTEx v10 全量统计，未按显著性预筛）
for pair in QTD000146:amygdala QTD000151:acc QTD000156:caudate QTD000161:cerebellum \
            QTD000166:cerebellum2 QTD000171:cortex QTD000176:dlpfc QTD000181:hippocampus \
            QTD000186:hypothalamus QTD000191:accumbens QTD000196:putamen \
            QTD000201:spinalcord QTD000206:substantianigra; do
  qtd=${pair%%:*}; tis=${pair##*:}
  python scripts/06c_extract_eqtlcat_brain.py "$qtd" "$tis"   # 可并行；已有文件自动跳过
done

# 2) 抽取目标基因的 eQTLGen 全量记录作为「全血·未筛选」同尺度基线（约 5 分钟）
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" scripts/06c_extract_eqtlgen_targets.R

# 3) 方向性复制 + 脑区/全血共定位复核（约 5 分钟）
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" scripts/06c_gtex_brain_validation.R
```

产出（`results/06_coloc_smr/`）：`gtex_brain_direction_replication.csv`、
`gtex_brain_replication_summary.csv`、`gtex_brain_coloc.csv`、
`gtex_brain_coloc_locus_summary.csv`、`eqtlgen_blood_unfiltered_coloc.csv`、
`brain_vs_blood_coloc_comparison.csv`。

> **⚠ 提取完整性：曾误判为「已核验无损」，2026-11-16 发现提取器真实丢数据，已修正并重验。**
>
> **最初（错误）的核验结论**：parquet 按染色体分区但存在 22 个跨染色体混合 row group；
> 当时核验了「5 个被跳过的混合组里目标基因行数为 0」「无重叠但未选中的 row group」
> 「13 个检不出的 IV 在 parquet 中确实没有记录」，据此判定「提取无丢失」。
>
> **实际存在的缺陷**：提取器除按染色体筛选外，还用 **eQTLGen 的 GRCh37 位点
> （±1.5 Mb）**去筛 parquet 的 row group，而 parquet 本身是 **GRCh38**。
> 同一 rsID 在两个版本间的坐标偏移实测中位 371 kb、最大 2.87 Mb（见 09b 偏移审计），
> 于是整段 row group 被跳过：
> - cortex 的 chr16+chr22 共 **96** 个 row group，原实现只选中 **72** 个，**漏掉 45 个**
>   （chr16 的 83 kb–8 Mb、28–32 Mb、50–69 Mb 等区间）。
> - 决定性实证：从「缺失集」随机抽 300 个 TRIOBP rsID，直接查远程 parquet，
>   **74 个确实存在于 parquet 且基因归属正确** → 提取器真实漏掉了变异，
>   **不是** GTEx 覆盖问题。原核验之所以漏判，是因为它只查了「目标 IV 所在的窄窗口」，
>   而丢失恰好发生在窗口**之外**的 row group（正是被位置筛掉的那部分）。
>
> **修正方案（三步，均已落地）**：
> 1. **GRCh38 基因锚点**：新增 `scripts/06c_fetch_gtex_gene_anchors.py`，
>    从 Ensembl REST 抓 23 个目标基因的 **GRCh38 TSS** →
>    `results/01_data/eqtlcat_brain/gtex_v10_gene_anchors_grch38.csv`。
>    ⚠ **不可**用本地 GTEx lite `.epi` 的 TSS——实测那是 **GRCh37**
>    （chr22 差 −396,007 bp、chr16 差 −33,898 bp），用之重蹈覆辙。
> 2. **row group 选择改为「GRCh38 cis 窗口相交」**：parquet 与锚点同坐标系，
>    无版本偏移。窗口 = TSS ±1 Mb（+150 kb 余量），**按染色体分别比对**
>    （全局比对会让 chr4/chr7 的 row group 误匹配 chr22 的窗口）。
>    22 个跨染色体混合组按「全部窗口」判断。
> 3. **NOL12 的 ENSG 已撤销**：eQTLGen 用 ENSG00000256872（Ensembl 返回 400），
>    现行 ID 为 **ENSG00000273899** → 旧实现 **NOL12 整基因 0 行**，
>    新实现按现行 ID 命中，cortex 补回 **6,814 行**。
>
> **修正后的核验结论（2026-11-16）**：
> - **对「读全 chr16+chr22 全部 96 个 row group」这一 ground truth 逐一核对：
>   cortex 的 19 个目标基因各自的不同 rsID 数与新提取结果**完全相等**
>   （ADAT1 7,997 / TRIOBP 6,774 / GCAT 6,700 / BCAR1 7,357 / CFDP1 7,687 …，
>   **19/19 一致，0 处偏少**）→ 新选择方式**可证无损**。
>   证据文件：`results/01_data/eqtlcat_brain/ground_truth_cortex_chr16_22_all_rowgroups.json`。
> - **13 个脑区全部重跑**：相对旧版新增 **87,718** 行（1,925,756 → 2,013,474），
>   **丢失 0 行**；唯一有 top eQTL 变化的是 **NOL12**（旧实现整基因 0 行）。
>   逐脑区核验记录：`results/01_data/eqtlcat_brain/extraction_verification_13tissues.json`
>   （复现脚本 `scripts/06c_verify_extraction.py`）。
> - 每个基因的 **top eQTL（SNP + p）除 NOL12 外完全不变** → **coloc 的信号来源未被破坏**。
>   重跑后 06c 的关键数字：方向性复制 32,877 组合 / 检出 30,996（94.3%）/ 显著 14,463 /
>   一致 10,521 vs 相反 3,942（72.7%）；脑区共定位 572 组合、**PP4>0.8 强信号 20 个、
>   提示性 9 个**；**位点级汇总表与修正前逐值相同**（RP11-252K23.2 PP4 0.990、
>   TRIOBP 0.957、GCAT 0.767、BCAR1 0.779、H1F0 0.596，各脑区支持数 13/11/3/1/1 不变）。
> - 全部 7 个关键 IV（rs2738814 / rs4820308 / rs11149831 / rs1017239 /
>   rs28595463 / rs1003689 / rs5756803）在 **13 个脑区全部检出**。
> - 修正后「检不出」的组合数下降，但**脑区 eQTL 样本量仅 180–298 的检出力限制
>   依然成立**，阴性结果仍只能解读为检出力不足。

## 已核实的真实编号（2026-11-13 核实，勿再凭记忆引用）

### FinnGen R12（manifest 已下载至 results/01_data/）
| 终点 | 名称 | 病例/对照 |
|---|---|---|
| 脑积水（主结局） | `G6_HYDROCEPH` | 2,897 / 463,029 |
| 交通性脑积水（PHH 病理亚型） | `G6_HCCOMM` | 753 / 497,451 |
| 梗阻性脑积水 | `G6_HCOBSTR` | 544 |
| SAH | `I9_SAH` | 4,180 |
| ICH | `I9_ICH` | 5,112 |
| 先天性脑积水（儿童，不用于主线） | `Q17_CONGEN_HYDROCEPHALUS` | 143 |

汇总统计 URL 模板（已验证 200）：
`https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_{endpoint}.gz`
主结局、SAH、ICH 均已下载到 `results/01_data/`。

### GTEx v8 eQTL（已验证）
`https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL.tar`（1.56 GB）

### SMR BESD / LD / 二进制（已验证）
- GTEx V8 lite: `https://yanglab.westlake.edu.cn/data/SMR/GTEx_V8_cis_eqtl_summary_lite.tar`
- 1000G EUR LD: `https://yanglab.westlake.edu.cn/data/SMR/EUR.tar.gz`
- SMR 二进制: `https://yanglab.westlake.edu.cn/software/smr/download/smr-1.3.1-win-x86_64.zip`

### eQTLGen（已下载核实，2026-11-13）
- 主 URL: `https://molgenis26.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/2019-01-31-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz`
  → 已下载至 `results/01_data/eQTLGen_cis_significant.txt.gz`（10,507,664 行，Phase I 血 n=31,684）
- **IEU OpenGWAS 回退路径已失效**：2024-05 起 IEU API 需 JWT token，未授权请求返回 HTTP 401。
  因此 MR 的暴露来源改为**本地 eQTLGen 文件**，不再依赖网络 API。
- **反向 MR 的结局侧不能用本地 eQTLGen 文本文件**：`eQTLGen_cis_significant.txt.gz`（10,507,664 行）
  实测为「**仅显著位点**」的预筛版（首 200 万行最大 P = 6.8e-49，无一行 P>0.05）。
  用它作反向 MR 的结局侧 = 按结局显著性筛选 → 条件化偏倚（collider / selection bias），效应量被系统性高估。
  绕过：用本地 BESD 经 `smr --beqtl-summary <prefix> --query 1.0` 提取**全量**汇总统计
  （127,337,391 行 / 14.3 GB，约 20 分钟）→ `results/01_data/eQTLGen_full_eqtl_summary.tsv`。
  实测提取出的疾病 IV 位点 eQTL 记录中 71% 的行 P>0.05（中位 P=0.328）→ 无条件化偏倚。
  ⚠ `--beqtl-summary` 只接受 BESD **前缀**（不带 `.besd`），否则报 "can not open ... .besd.epi"。
- SMR 用 BESD: `results/01_data/eQTLGen_BESD/*.besd`（esi 第 1/2 列为 chr/rsID，与 FinnGen 直接对齐；
  GTEx lite 的 probe ID 是 GTEx gene ID，与 FinnGen SNP 无法对齐，故不用于 SMR）
- probe→symbol 映射: `results/01_data/eQTLGen_probe_symbol_map.csv`（由 eQTLGen 文本文件生成，16,987 条）
- **人→鼠同源映射（07）**: `results/01_data/ortholog/homologene.data`
  （NCBI HomoloGene build68，275,237 行纯文本，`hid/taxid/GeneID/Symbol/proteinID`）
  → 人（tax 9606）与鼠（tax 10090）按 hid 连接得 16,766 对；候选 1,118 基因命中 915 个，
  其中 879 个同时存在于 GSE168704 的小鼠基因列表。

### GEO 数据集（2026-11-13 已逐条核实 acc.cgi，勿再凭记忆引用）
| GSE | 组织/分组 | n | 用途 | 把握度 |
|---|---|---|---|---|
| GSE121867 | 人 CSF cell-free exRNA，IVH（含脑积水/VP 分流信息） | 70 | **最贴近 PHH**（发现集） | 高 |
| GSE110226 | 人脉络丛组织，AD/FTD/HD vs 正常 | 20 | CSF 稳态中枢（验证集） | 高 |
| GSE13353 | 颅内动脉瘤壁，破裂 vs 未破裂 | 11 vs 8 | SAH 上游（发现集） | 高 |
| GSE54083 | 颅内动脉瘤壁，破裂 vs 未破裂 vs 浅表颞动脉 | 8 vs 5 vs 10 | SAH 上游（验证集） | 高 |
| GSE122897 | 颅内动脉瘤壁 RNA-seq，破裂/未破裂/对照动脉 | — | SAH 上游（验证集） | 高 |
| GSE36791 | **破裂颅内动脉瘤外血**（原 README 误记为 TBI） | 61 | 血液层面出血反应 | 中 |

- GSE168704（Dani 2021, Nat Neurosci）——**2026-11-14 已核实并下载**：
  小鼠脉络丛单细胞 + 单核，图谱覆盖 LV/3V/4V 与胚胎/成年/老龄。
  补充文件（已存 `results/01_data/GSE168704/`）：
  `GSE168704_sc_rna_counts.{mtx.gz, genes.tsv.gz, barcodes.tsv.gz}`（19,250 基因 × 15,620 细胞）
  + `GSE168704_sc_metadata.tsv.gz`（作者标注 cell.id：Epithelial 9,076 / Mesenchymal 3,899 /
  NeuroGlia 1,142 / Endothelial 957 / Immune 546）。07 直接用作者注释 + org.Mm.eg.db 同源映射。
- **GSE121867 已弃用**（2026-11-14 核实）：70 例全为 IVH，**无对照**（condition 唯一值
  "Intraventricular Brain Hemorrhage"），无法做 case-control DEG，不进入 DEG 流程。
- 分组声明写在 `config/config.yaml` 的 `candidate_gse`（`group_col` + `case_pattern`），
  02 脚本按显式声明分组并把每组样本数写入日志，不再靠自动猜测列名

## 本机环境限制与已实施的绕过（重要）

| 限制 | 影响 | 绕过方案（已实测） |
|---|---|---|
| **IEU OpenGWAS 需 JWT** | MR/暴露无法走 API | 用本地 eQTLGen 文本 + BESD |
| **无 R 版 BESD 读取器** | `qtlbgen` / `BEDPRS` 在 Bioc 3.23 与 CRAN 均**不存在**（实测：3.14–3.23 全部发布版本的 PACKAGES 索引中均无此二包；其 Bioc 落地页只返回通用 Help 页）；R 侧无法直接读 `.besd` | 用 SMR 二进制自身的 `--beqtl-summary <prefix> --query 1.0` 导出全量汇总统计（已实测 127,337,391 行 / 14.3 GB），R 直接读该 TSV |
| **无 plink** | `clump_data()` 不可用 | BEDMatrix 读 g1000_eur，自写 plink 风格贪心 clumping |
| **TwoSampleMR 0.7.14 `harmonise_cleanup_variables()` 无条件写 `eaf.exposure`** | 缺 eaf 列 → harmonise 整表失败 → Q/Egger/PRESSO/Steiger/LOO 全 NA | 05 暴露侧补 `eaf.exposure := 0.5`（eQTLGen 无 EAF，0.5 不会被判 palindromic） |
| **`mr_heterogeneity` IVW 名为 "Inverse variance weighted"** | 按 "MR IVW (fixed effects)" 取值 → Q_p 恒 NA | 05 改用真实方法名，并保留 grepl 兜底 |
| **`mr_leaveoneout` P 值列名为 `p`** | 用 `loo$pval` → LOO 全 NA | 05 改用 `intersect(c("p","pval"), names(loo))` |
| **`run_mr_presso` 全局检验列为 `$Pvalue`，且需 ≥4 个 IV** | 用 `$pvalue` / 3 IV 报错 → PRESSO 全 NA | 05 改用 `$Pvalue` + `as.data.frame(dat)` + `nrow(dat) >= 4` 守卫 |
| **`directionality_test` 返回 `correct_causal_direction` / `steiger_pval`** | 按 `snp_r2.exposure > snp_r2.outcome` 取值 → Steiger 全 NA | 05 改用真实字段名 |
| **forestploter 单图超过 50 英寸上限** | 385 行森林图报错 | 05 分页绘制（40 行/页）+ `limitsize = FALSE` |
| **`data.table` 的 `[` 优先解析同名列** | `eq[eq$gene == gene]` 恒为 TRUE → 每个基因拿到全部记录（coloc 结果静默错误） | 06/07 函数参数改名 `gene_symbol`，不与列名冲突 |
| **Ensembl REST 批量 homology POST 已 404；BioMart 改版** | 人→鼠同源映射不可用 | 07 改用本地 NCBI HomoloGene build68（275,237 行纯文本，一次下载离线映射） |
| **`org.Mm.eg.db` SYMBOL keytype 只含小鼠符号** | 直接查人类 symbol 全部落空 | 同上（HomoloGene），Ensembl REST 单 symbol GET 仅作退化兜底 |
| **Windows R 无 zcat** | `fread(cmd="zcat ...")` 失败 | `fread()` 原生读 `.gz`（已验证 21M 行 20s） |
| **`system2("bash", ...)` 报 WSL 错误** | 外部 shell 管道不可用 | 全部改用纯 R（data.table / BEDMatrix）；run_all.R 需要跑 .sh 时显式指向 `C:/Program Files/Git/bin/bash.exe`（`Sys.which("bash")` 命中的是 System32 的 WSL bash，必然失败） |
| **`log_msg`/`paste0` 的 collapse 冲突** | `log_msg(..., collapse=)` 或 log_msg 内部写 `paste0(..., collapse="")` 时，两个 collapse 撞名 → 「collapse 有多个对应实参」报错（曾在 01_download 尾部触发） | 00_common.R 的 log_msg 分两步：`body <- paste0(...)` 再 `paste(body, collapse="")` |
| **`commandArgs(trailingOnly=TRUE)[1]` 无参数时返回 NA** | `run_all.R` 不带参数跑会因 `if (NA == "all")` 直接报「需要TRUE/FALSE值」| 取参后判 `length() && !is.na() && nzchar()` 再给默认值 |
| **关键中间文件没有生产脚本** | `iv_snp_positions_grch37.csv`（09b 的输入）与 `eQTLGen_probe_symbol_map.csv`（05b/06b/06c 四处引用）都是会话中手工生成的 → 换机重跑必报「缺少文件」| 新增 `09c_prepare_iv_positions.R`（从全量 eQTL 汇总统计提取，双源交叉校验）；probe 映射改由 `05b_prepare_reverse.R` 第 0 步幂等生成 |
| **SMR 的 GWAS 侧需固定列名** | 不能直接用 FinnGen 原始 .tsv | `01b_prepare_gwas.R` 生成 `.min.smr.tsv`（snp/A1/A2/freq/b/se/p/N） |
| **SMR 拒绝含空字段的行** | 报 "column number is not correct in row N" | `01b_prepare_gwas.R` 丢弃空字段行并按 SNP 去重 |
| **SMR 1.3.1 无 `--seed` 选项** | 加了会 rc=1 "Invalid option" | 已移除 |
| **SMR 单结局约 1 小时，5 个结局串行需约 5 小时** | 迭代过慢 | SMR 各结局写独立 `.smr`，**可安全并行**；拆出 `06b_smr_summary.R` 单独做汇总+整合，无需重跑 SMR |
| **SMR 渐进写盘，中途 kill 会留下半截 `.smr`** | 文件存在但行数不足，被误判为「已完成」 | 幂等判据改为**行数 ≥ 15,000**（而非文件大小），不完整则重算 |
| **目录残留调试 `.smr` 文件被 glob 进汇总** | 同一结果重复计入 → 行数与 FDR 全错 | 06b 只汇总本次声明的结局对应的 `smr_<outcome>.smr`；已删除 `smr_eqtlgen_test.smr` |
| **06 整合步骤的 MR 证据 fallback 把全部 77 个 MR 基因当显著** | `mr_sig` 全 FALSE 时走 `else if` 分支全量纳入 → 人人 evidence_score=2，整合表失去判别力 | 移除该 fallback；`mr_sig` 存在即按其取值，无该列时才按 FDR<0.05 推导 |
| **coloc 候选上限会截断 MR 显著基因** | 05 扩容到 250 候选后，5 条 MR 显著基因有 4 个被 `head(60)` 截断 → coloc 对「最强证据」零覆盖，PP4>0.8 结果从 2 条变成 0 条 | 06 改为：MR 显著基因**无条件强制纳入**共定位候选（不受 `max_candidates` 与转录组候选交集限制）；修复后恢复 2 条强共定位 |
| **正反向 MR 的 beta 符号不能用作方向一致性判据** | 正向 beta = Cov(表达,疾病)/Var(暴露IV)，反向 beta = 同一协方差的另一个回归方向的斜率 → 符号在代数上必然相同，符号比较不含信息 | 方向性诊断改用 **Steiger 检验**；双向对照按 `(gene, outcome_set)` 匹配（只按 gene 匹配会跨结局错误配对） |
| **GTEx lite BESD 与 GTEx Portal API 只返回显著位点** | Brain_Cortex 的 `.besd` 导出 710,612 行、p 值上界 9.99993e-06（该组织 nominal 阈值），**无一行 p>0.05**；API 同理（TRIOBP v8 10,120 条、最大 p=5.31e-05）→ 用它们做共定位 = 按结局显著性预筛，构成条件化偏倚（与 eQTLGen 文本文件同一个陷阱） | 改用 **eQTL Catalogue** 的 GTEx v10 `*.all.parquet`（全量统计，实测 cortex 提取结果 91.3% 的行 p>0.05、中位 p=0.466）；`scripts/06c_extract_eqtlcat_brain.py` 远程按 row group 读取，不整包下载 |
| **eQTL Catalogue 的 parquet 远程读取会被 HTTP 传输中断** | `aiohttp ClientPayloadError: Not enough data to satisfy content length` → 中途失败并留下**仅表头的残文件**（旧逻辑用 `size>0` 判完成 → 静默跳过该脑区） | 提取脚本改为：按 row group 逐个读取并即时落盘 + 每组最多重试 5 次 + 原子替换（`.part` → `os.replace`）；完成判据改为 `size > 1000`；读 parquet footer 也加重试 |
| **eQTL Catalogue 基于 GRCh38，eQTLGen 基于 GRCh37** | 同一 rsID 的 REF/ALT 在不同链上可能互为互补（A↔T、C↔G）→ 直接比较 beta 会误判方向相反 | 06c 的 `harmonise_b()` 同时处理「同向 / 反向 / 互补同向 / 互补反向」四种情形 |
| **eQTL Catalogue 的 parquet 含 22 个跨染色体混合 row group** | 提取器若用 `row_group.chr_stats.min in need_chr` 判定，chr15/16、chr21/22、chr2/22、chr3/4、chr6/7 这 5 个混合组会被整组跳过 | 混合组的 `chromosome` statistics 是字典序 min/max，不能据此判归属 → 混合组一律按「全部目标窗口」判断位置相交并纳入 |
| **跨基因组版本的位置窗口筛选会丢掉真实变异** | parquet 是 GRCh38，eQTLGen 是 GRCh37；同一 rsID 坐标偏移中位 371 kb、最大 2.87 Mb（09b）→ 用 GRCh37 窗口筛 GRCh38 的 row group 会整段跳过。实测 cortex chr16+chr22 的 96 个 row group 只选中 72 个，**漏 45 个**；抽 300 个「缺失」TRIOBP rsID 直查远程 parquet，**74 个确实存在且基因归属正确** | ① row group 选择一律用**与数据源同一坐标系**的坐标（本项目用 Ensembl REST 的 GRCh38 TSS，脚本 `06c_fetch_gtex_gene_anchors.py`）；② 窗口相交判据**按染色体分别比对**（全局比对会让 chr4/chr7 的组误匹配 chr22 的窗口）；③ 修正后必须与「读全该染色体全部 row group」的 ground truth 逐一核对 rsID 数（cortex 19/19 基因完全一致） |
| **本地 GTEx lite `.epi` 里的 TSS 是 GRCh37，不是 GRCh38** | chr22 差 −396,007 bp、chr16 差 −33,898 bp → 拿它选 parquet 的 row group 等于把同一个错再犯一遍 | 只用 Ensembl REST `lookup/id` 取 GRCh38 TSS（`06c_fetch_gtex_gene_anchors.py`）；GTEx v8 的 `.egenes.txt.gz` 里 `gene_start/gene_end` 才是 GRCh38，可作交叉校验 |
| **Ensembl 基因 ID 会被撤销** | NOL12 的 eQTLGen ENSG `ENSG00000256872` 已被撤销（Ensembl lookup 返回 HTTP 400）→ 按旧 ID 过滤会得到**整基因 0 行** | `06c_fetch_gtex_gene_anchors.py` 在 lookup 失败时回退 `lookup/symbol/homo_sapiens/<symbol>`，取现行 ID（NOL12 = `ENSG00000273899`）；提取器同时接受新旧两个 ID 作为 `molecular_trait_id` 匹配键 |
| **Ensembl REST 的多 ID 批量 lookup 会 400** | `lookup/id/ENSG1,ENSG2,...` 返回 HTTP 400 | 逐个 `lookup/id/<id>` 查询（23 个基因约 1 分钟） |
| **GRCh37→GRCh38 位置偏移远大于两个共享位点的观测值** | README 曾写「chr16 差 34 kb、chr22 差 396 kb」——这两个数只来自那 2 个共享位点。全量实测 367 个 IV SNP：中位 **371 kb**、p90 675 kb、最大 **2.87 Mb**；**54/367 需 >500 kb 位移、13/367 需 >1.5 Mb** | 09b（`scripts/09b_grch_offset_audit.R`）把偏移量化并留档；所有跨库匹配一律用 rsID；如必须用位置，窗口需 ≥ ±3 Mb。**不要再用 34 kb / 396 kb 当上界** |
| **脑区 eQTL 样本量仅 180–298（GTEx v10）** | 全基因组显著性阈值(5e-8)几乎无位点可达 → 若照搬主分析的「显著 eQTL 中位位置 ±500kb」定义，基因会被整体跳过、coloc 复核变成空跑 | 区域中心改为：优先用显著 eQTL 中位位置，若无显著 eQTL 则回退到该基因全部 eQTL（cis 窗口）的中位位置 |
| **脑区 PP4 与主分析 PP4 不在同一尺度** | 主分析 06 的 eQTL 侧用 eQTLGen **仅显著**文件（~700 SNP），脑区用**未筛选**（~3,000 SNP）→ 两个 PP4 不能直接比较 | 06c 额外建立「全血 · 未筛选」基线（`06c_extract_eqtlgen_targets.R` 从 127M 行全量统计抽 160,023 行），用**完全相同**的流程重跑，再做脑区 vs 全血对照 |
| **共定位窗口常被多个基因共享** | chr16 rs2738814 被 BCAR1 + RP11-252K23.2 共享；chr22 rs4820308 被 GCAT + H1F0 + TRIOBP 共享 → 高 PP4 不能归因到单一基因 | 06c 每个结果记录 `driver_snp` / `driver_gwas_p` / `n_genes_in_window`，并输出位点级汇总 `gtex_brain_coloc_locus_summary.csv`（`attribution` 列标注 `shared_2_3_genes` 等） |
| **IRanges 导出 S4 `cor`，遮蔽 stats::cor** | WGCNA 内部 `parse(text="cor(...)")` 解析到 IRanges::cor → 参数报错 | 03 中 `assign("cor", WGCNA:::cor, globalenv())`（detach IRanges 不可行，org.Hs.eg.db 依赖它） |
| **WGCNA 在 3.5 万基因上极慢** | blockwiseModules 数小时不返回 | 先按 MAD 取前 2,000 个高变基因再构网 |
| **GEO series matrix 缩放不统一** | GSE13353/GSE36791 是线性值，limma 算出 logFC 高达 12513 | 02 加 `detect_scale()`（q99>100 → linear）与 `log_transform_if_needed()`（log2(x+1)） |
| **YAML 科学计数法被解析成 character** | `sprintf("%g", "5e-8")` 报「'%g'的格式无效」 | config 写 `5.0e-8`；脚本内加 `numify()` 兜底 |
| **Enrichr 前端改版** | `POST /Enrichr/enrich` 现返回 HTML 落地页 | 改用 `POST /Enrichr/addList` → `GET /Enrichr/enrich?userListId=<id>&backgroundType=<lib>` |
| **AlphaFold files 端点需浏览器 UA 且 v4 已下线** | 无 UA → 403；v4 → NoSuchKey | 带 `User-Agent` 头 + 先查 `/api/prediction/<acc>` 取 `latestVersion` 与 pLDDT |
| **meeko 在 Windows 写 NUL 填充字节** | 把 "MODEL" 拆成 "MO\x00DEL" → Vina 报 "Unexpected multi-MODEL tag" | 写盘前先 `.replace("\x00","")`，再截取第一个 model |
| **Vina `--out` 不能与 `--ligand` 同路径** | Vina 会覆盖输入配体，下一轮读到上轮结果 | 输出改用 `<tag>_docked.pdbqt` |
| **PhenoScanner 主机在本机不可达** | `curl` 全部端点返回 `000`（连接失败），WebFetch 返回 `502`；且其 API 需注册 token，本助手不可代为输入凭据 | 改用 **FinnGen R12 汇总统计**做混杂检验（与结局同源、同祖源、同 GRCh38，按 rsID 精确匹配）；混杂表型下载见 `scripts/09_confounder_download.sh` |
| **FinnGen R12 的 tabix 索引 seqname 是纯数字（`16`），不是 `chr16`** | `scanTabix(GRanges("chr16",…))` 报「'chr16' not present in tabix index」 | 去掉 `chr` 前缀 |
| **远程 tabix（HTTP range）在大区间读取时不稳定** | 出现 `Libcurl error 16 (HTTP2 framing layer)` / `Failed to read BGZF block`，长任务中途断裂 | 混杂检验改用**完整下载 + rsID 精确匹配**（每表 ~820 MB），不依赖远程 range 读取 |
| **eQTLGen 是 GRCh37、FinnGen R12 是 GRCh38** | 同一 rsID 位置偏移很大：在 367 个 IV SNP 上实测 **中位 371 kb、p90 758 kb、最大 2.87 Mb**（chr1 的 2.42 Mb、chr2 的 2.87 Mb 最甚；chr16 共享位点处恰为 34 kb、chr22 共享位点处恰为 396 kb——这两个数只代表两个共享位点，**不能当作全局上界**）→ 按位置窗口匹配会大量漏掉 SNP | 一律**按 rsID 精确匹配**；若必须用位置，先做 liftover 或用足够宽的窗口（≥±3 Mb 才安全）。偏移明细见 `results/01_data/iv_snp_grch37_grch38_offsets.csv` |
| **`data.table` 的 `by=.I` 会丢弃 `j` 之外的列** | `d[, .(rsids=unlist(strsplit(rsids,","))), by=.I]` 后 `pval`/`beta` 等列消失 → 后续引用报「找不到对象」 | 在 `j` 里显式列出所有需要的列 |
| **「方向相反 N 次」的计数会把 5 个疾病结局当成 5 票** | 混杂检验里同一个 (gene, SNP, 表型) 在 5 个疾病结局上各出现一次 → 140 行显著关联其实只有 **28 个独立单元**；且疾病 beta 在不同结局上会变号（ich 的 \|beta\| 中位仅 0.024，是最弱的结局），方向判定在 28 个单元中只有 8 个跨结局一致、**20 个翻转** | 09 增加 §7b：先折叠到 (gene,SNP,表型) 再判方向，输出 `confounder_direction_stability.csv`；报告只认「跨结局稳定反向」的条目（当前仅 RP11-252K23.2） |
| **同一 (SNP, 表型) 被多基因共享时，「混杂 vs 暴露」的方向判定随基因归属翻转** | rs1003689 与 BMI 的关联，对 H1F0（暴露 beta=+0.334）判定为同向、对 TRIOBP（−0.232）判定为反向 —— 暴露 beta 是**基因特异**的，同一位点对不同基因可有相反符号 | 09 输出 `confounder_shared_snp_direction.csv` 显式标注；该轴**不能独立于基因**用于混杂判定 |
| **05 缺幂等保护** | 误跑一次会覆盖 `mr_results_main_fdr.csv`，而 06/06b/10 都直接依赖它 → 下游表与报告静默脱节 | 05 增加指纹（候选基因 md5 + 关键参数）写入 `mr_run_manifest.txt`；指纹一致且主结果存在则跳过（`MR_FORCE=1` 强制重跑，`MR_FP_ONLY=1` 只补写指纹） |
| **报告表格的「无数据」判断只判 NA 会漏掉空字符串** | `conf_gene$conf_traits` 在无混杂关联时是 `""`（`paste(character(0), collapse=";")` 的结果）而不是 NA → `ifelse(is.na(x), "—", x)` 原样输出 `""` → 报告表格出现**空单元格**，看不出是「无混杂关联」还是「渲染失败」 | 判空必须同时判 NA 与 `nchar(trimws(x)) == 0`；10 中统一输出 `—（无显著混杂关联）` |
| **分布表的区间标签若写成 `>500kb` / `>1.5Mb` 会被读成嵌套** | 09b 的偏移分布实际是互斥的 6 个带（500kb–1.5Mb 与 >1.5Mb），但标签 `>500kb`、`>1.5Mb` 并列出现 → 读者会以为后者包含前者，与正文「>500 kb 共 54 个」核对不上（表里 41） | 标签写成显式上下界：`500kb-1.5Mb` 与 `>1.5Mb`；正文改为「>500 kb 共 54 个（其中 >1.5 Mb 的 13 个）」 |
| **Markdown 表格单元格里的竖线必须转义** | `\|log2FC\|`、`\|r\|` 这类写法若不转义，Markdown 会把该行拆成 6 列（表头只有 4 列）并渲染出空单元格 | 写成 `\\|log2FC\\|`；10b 检查脚本会按「未转义的竖线」切分并校验列数 |
| **报告的表格/章节缺陷不会让 R 报错** | 本项目已出现过的静默失真：未转义竖线导致的列错位、只判 NA 导致的空单元格、`format()` 对列返回向量导致的 N×N 重复行、章节块追加顺序错误 —— 全部不报错，只让报告悄悄失真 | 新增 `scripts/10b_check_report_consistency.R`（`run_all.R` 的 `report_check` 阶段）：检查每个表格的列数一致性与空单元格、3.5/3.6/3.7 必须在 4.x 之前、关键数字与源 CSV 一致；退出码非 0 即失败（已用注入已知 bug 的方式验证过能捕获） |

### LD clumping 的两个陷阱（已在 05 中修正并验证）
1. **不能用单个 logical 数组同时表示「保留/剔除/未考察」**——那样未考察的 SNP 永远不会被考察，
   CLDN5 会从 656 个 IV 错误地塌缩成 1 个。现用 `state` 三态 + 完整相关矩阵，CLDN5 656→3。
2. `BEDMatrix` 的 `bm[, idx]` **保持请求顺序**（已用 `cor()==1` 验证），但 `identical()` 会因
   dimnames 不同而返回 FALSE——不要据此误判为错位。

## 模块与阈值（config/config.yaml 为唯一事实来源）

| 模块 | 脚本 | 关键阈值 |
|---|---|---|
| 转录组 DEG | 02 | adj.P<0.05, \|log2FC\|>1（<10 例放宽 0.585）；fallback: P<0.05 且 ≥2 数据集同向；Combat 批次校正（5 批次，保留分组协变量） |
| WGCNA | 03 | 样本 ≥15 才做；MAD 前 2,000 基因；软阈值需 truncated.R²≥0.85 **且 slope≤-1**；**每数据集内算相关 → Fisher-z meta（n-3 权重，≥3 数据集）**；\|r_meta\|>0.5 & P<0.05；kME>0.8；GS>0.2 |
| 富集 | 03 | q<0.05；GSEA \|NES\|>1, FDR<0.25（fgsea + KEGG gene set）；STRING≥0.4, hub 前 10 |
| ML | 04 | ≥2 算法交集；AUC 单基因>0.7 / 联合>0.8；bootstrap 1000；**仅作优先排序** |
| cis-MR | 05 | IV: cis±1Mb, P<5e-8(放宽5e-6), r²<0.001, F>10；候选上限 250（先验基因∪反向MR基因∪方向一致∪\|logFC\| 排序）；IVW FDR<0.05；Q/Egger/PRESSO>0.05；LOO+Steiger |
| 反向 MR | 05b | 暴露=疾病全基因组显著 SNP（G6_HYDROCEPH / I9_SAH）；结局=eQTLGen **全量** cis-eQTL（BESD `--query 1.0` 提取，无显著性预筛）；IV=基因在疾病 IV 位点上的 cis-eQTL（F>10 + LD clumping）；结局为表达→效应量为标准化 beta（非 OR）；Wald ratio + Steiger |
| coloc/SMR | 06 | 候选上限 60；PP.H4>0.8（0.5–0.8 提示性）；SMR FDR<0.05 + HEIDI>0.05 |
| 高置信 | 06 | evidence_score = MR显著×2 + coloc强×2 + coloc提示×1 + SMR通过×1；>0 为高置信 |
| 单细胞 | 07 | nFeature 200-6000、MT<20%（脑组织）；DoubletFinder；Harmony（按脑室）；作者注释；目标：脉络丛/室管膜/小胶质/星形 |
| 对接 | 08 | PDB<2.5Å 否则 AF pLDDT>70；盒子随受体半径（20–60Å）；≤-7 强 / -5~-7 中 |

## 已完成模块的实测结果（2026-11-14）

| 模块 | 关键产出 |
|---|---|
| 02 转录组 | 5 个 GEO 数据集（155 样本，Combat 校正，35,681 基因）；DEG 候选 **1,118** 个；方向一致 **31** 个 |
| 03 WGCNA | 软阈值 power=3（truncated.R²=0.921, slope=−1.444）；9 个模块；关键模块 **ME1**（Fisher-z meta r=0.582, P=3.4e-15）；hub 基因 18 个 |
| 03 富集/PPI | GO 118 条、KEGG 30 条、GSEA 27 条（22 显著）；PPI hub 前 10：PIK3CD / TFRC / TYROBP / ICAM1 / FCGR3B / IL7R / CTSS / CD36 / HSPA5 / NRAS |
| 04 ML | 联合 AUC **0.868 [0.803, 0.924]**；3 个特征基因：ARMCX5-GPRASP2 / LOC101930489 / PLIN2（仅作优先排序） |
| 05 cis-MR | 250 候选基因 × 5 结局 → **815 条主检验**；**FDR<0.05 显著 5 条**：GCAT→脑积水 OR 1.94 [1.48,2.56] P=2.1e-6 FDR=8.5e-4（5 IV，Q_p=0.857 / Egger 0.736 / PRESSO 0.598 / Steiger TRUE / LOO min P=1.6e-6）；MICALL1→脑积水 OR 5.66 [2.37,13.49] P=9.2e-5 FDR=0.020（1 IV）；CFDP1→SAH OR 1.49 [1.21,1.82] P=1.5e-4 FDR=0.024（4 IV，Q_p=0.741 / Egger 0.461 / PRESSO 0.568）；RP11-252K23.2→SAH OR 1.40 [1.29,1.53] P=1.7e-14 FDR=1.4e-11（1 IV）；TOMM22→ICH OR 0.34 [0.20,0.58] P=9.9e-5 FDR=0.020（1 IV）。**注**：5 条显著中 3 条只有 1 个 IV（敏感性检验不可估），需复核 |
| 05b 反向 MR | 疾病 IV（脑积水 216 / SAH 398 个全基因组显著 SNP）→ eQTLGen 全量 cis-eQTL；92 个基因有 IV 位点 eQTL（脑积水 75 / SAH 17），**FDR<0.05 显著 22 个**；TRIOBP→脑积水 beta=−2.951、H1F0→脑积水 1.990、RP11-252K23.2→SAH 3.615（均为 1 IV 的 Wald ratio）。**⚠ 全部 92 个基因均只有 1 个 IV** → Q/Egger/PRESSO/LOO 全部不可估计（NA）；Steiger TRUE 81 / FALSE 10 / NA 1 |
| 06 coloc | 305 个基因-结局对、61 基因、0 报错；**PP4>0.8 强共定位 2 条**（RP11-252K23.2→SAH PP4=**0.993** / n_SNP=732；TRIOBP→脑积水 PP4=**0.967** / n_SNP=777），0.5–0.8 提示性 1 条（TOMM22→ICH PP4=0.670）。⚠ 扩容前为 0 条——原因是候选上限把 MR 显著基因截断掉了，修复见下方「coloc 候选截断」 |
| 06 SMR | eQTLGen BESD 全基因组 cis-eQTL（15,701 个有 P<5e-8 的 probe）× 5 结局（**并行运行**，各约 1 小时）；共 78,505 行检验；**FDR 显著 2 条**（TRIOBP→脑积水 p_SMR=2.44e-8 / FDR=9.6e-4 / HEIDI P=0.035；RP11-252K23.2→SAH p_SMR=7.63e-14 / FDR=6.0e-9 / HEIDI P=0.005），**两条均未通过 HEIDI**（提示 LD 驱动而非共因果）→ 按规则剔除；其余结局（交通性/梗阻性/ICH）FDR 显著 0 条 |
| 06 整合 | 1,123 个候选基因，**evidence_score > 0 的基因 6 个**：RP11-252K23.2（MR强×2 + coloc强×2 = **4**）、TOMM22（MR×2 + coloc提示×1 = 3）、TRIOBP（coloc强×2 = 2）、MICALL1 / GCAT / CFDP1（MR×2 = 2）；SMR 通过仍为 0 |
| 06c 脑组织 eQTL 验证 | eQTL Catalogue GTEx v10 **13 个脑区全量统计**（未按显著性预筛，cortex 91.3% 的行 p>0.05、中位 p=0.466）。**方向性复制**：32,877 个 gene×tissue 组合，脑区中可检出该 IV 的 30,996（94.3%），脑区显著 14,463，**方向与 eQTLGen 全血一致 10,521 / 相反 3,942（一致率 72.7%）**。**共定位复核**（含「全血·未筛选」同尺度基线，160,023 行）：RP11-252K23.2→SAH **13/13 脑区支持**（PP4 最高 0.990 / 中位 0.981 vs 全血基线 0.993）；TRIOBP→脑积水 **11/13 脑区支持**（最高 0.957 / 中位 0.889 vs 0.967）；GCAT→脑积水脑区最高 0.767 而全血仅 1.2e-05（证据在脑组织更强）；脑区共定位 572 个组合、**PP4>0.8 强信号 20 个、提示性 9 个**；全血未筛选基线 46 组合、PP4>0.8 仅 2 个。⚠ 5 个显著组合只对应 **2 个独立 GWAS 位点**且均被多基因共享（chr16 rs2738814：BCAR1+RP11-252K23.2；chr22 rs4820308：GCAT+H1F0+TRIOBP），**无单基因窗口** → 只能支持「该位点共定位」，不能归因到单一基因。**提取完整性（2026-11-16 发现缺陷并修正后重验，详见下文「提取完整性」块）**：13 个脑区全部重跑，相对旧版新增 87,718 行、**丢失 0 行**；与「读全 chr16+chr22 全部 row group」的 ground truth 逐一核对，cortex **19/19** 基因的不同 rsID 数**完全一致**；每个基因的 top eQTL（SNP + p）除新增的 NOL12 外完全不变 → **coloc 的信号来源与全部结论未被破坏** |
| 07 单细胞 | GSE168704 小鼠脉络丛 15,574 细胞 / 15 簇（作者注释 5 类）；HomoloGene 映射 **888/1,128** 候选基因；定位通过（pct_exp>0.25 & n_cells≥50 & 细胞类型内前 50% 表达）**3,651 基因-细胞对 / 502 基因**；AQP1 定位至脉络丛上皮（99.1% 细胞阳性，细胞类型内排名第 52/7,091）；HPA 228 条记录 |
| 08 药物/对接 | DGIdb 互作 6,251 条；DSigDB 富集 302 条；对接 8 条（强结合 3：CTSG+JNJ-10311795 −9.585、AURKC+BI-847325 −8.611、ABCG2+RETUSIN −7.847） |
| 09 IV 混杂检验 | FinnGen R12 同源汇总统计（17 个混杂表型，P<5e-8），按 rsID 精确匹配 364 个正向 MR 的 cis-eQTL IV SNP（反向 MR 的 5 个疾病位点 SNP 不纳入，避免假阳性）→ **15 个 IV SNP 显著关联**，涉及 70/168 个基因-结局组合。**关键发现**：混杂关联的 IV 全部落在 §3.5.2 已识别的两个多基因共享位点内（chr16 rs2738814 附近：rs11149831/rs1017239/rs28595463；chr22 rs4820308 附近：rs1003689）。RP11-252K23.2 的唯一 IV 与 CHD（P=5.1e-14）/心梗/降压用药显著关联；CFDP1 的 rs1017239 与 CHD/心梗关联；TRIOBP/H1F0 的 rs1003689 与 BMI（P=4.5e-8）关联。⚠ **混杂关联与「位点级归因受限」是同一现象的两面** → 两条最强候选均不能读作基因特异因果证据，也不能读作已证实的混杂解释。**⚠ 方向稳定性检验（新增）**：140 行显著关联折叠到 (gene,SNP,表型) 层面只剩 **28 个独立单元**（5 个疾病结局为伪重复）；方向跨结局一致的仅 **8/28**（其中 **3 反向 / 5 同向**），**20/28 随结局翻转**（混杂 beta 固定、疾病 beta 变号）→ **只有 RP11-252K23.2**（rs11149831 与 CHD/心梗/降压用药在 5 个结局上全部反向）构成方向性混杂证据；同向单元（LYZ/EDN3/MLKL）不支持混杂解释，CFDP1/BCAR1/H1F0/TRIOBP 因方向翻转也不能。另：共享 (SNP,表型) 的「混杂 vs 暴露」方向判定随基因归属翻转（rs1003689/BMI：对 H1F0 +0.334 vs TRIOBP −0.232），该轴无法独立于基因做混杂判定 |
| 09b 基因组版本偏移审计 | eQTLGen（GRCh37）→ FinnGen R12（GRCh38）坐标偏移实测：367 个 IV SNP 按 rsID 精确匹配，染色体编号全部一致；绝对偏移 **中位 370,684 bp**、p90 675,277、p99 2,614,916、**最大 2,865,122 bp（≈2.87 Mb）**；**54/367 需 >500 kb 位移、13/367 需 >1.5 Mb**。分布：26 个 <10 kb、103 个 10–50 kb、182 个 100–500 kb、41 个 500 kb–1.5 Mb、13 个 >1.5 Mb；偏移最大在 chr9（中位 2.61 Mb）。**结论**：所有跨库匹配一律按 rsID 精确匹配；若必须用坐标，窗口需 ≥ ±3 Mb（此前 ±700 kb 的做法会漏掉 54/367 个 IV SNP）。已作为最终报告 §3.7 |

**综合判读**：MR 在候选扩容到 250 后得到 **5 条 FDR 显著**结果（其中 3 条只有 1 个 IV，
敏感性检验不可估）；coloc 得到 **2 条强共定位**（PP4=0.993 / 0.967）+ 1 条提示性；
SMR 仍**未给出任何通过 HEIDI 的信号**（其 2 条 FDR 显著信号均提示 LD 驱动）。

三条路径的交集高度集中在两个基因上：

| 基因 | 正向 MR | 反向 MR | coloc | SMR | 解读 |
|---|---|---|---|---|---|
| **RP11-252K23.2** | SAH FDR=1.4e-11（1 IV） | SAH FDR=2.8e-209（1 IV） | SAH PP4=**0.993** | FDR 显著但 HEIDI P=0.005（不通过） | 三路径一致，但 SMR 的 LD 警告与反向 MR 的位点聚集需正视 |
| **TRIOBP** | 脑积水 不显著 | 脑积水 FDR≈0（1 IV） | 脑积水 PP4=**0.967** | FDR 显著但 HEIDI P=0.035（不通过） | 共定位强 + 反向显著；正向不显著 |
| **TOMM22** | ICH FDR=0.020（1 IV） | — | ICH PP4=0.670（提示性） | — | 双向证据均弱（1 IV） |

最强候选来自 MR + coloc + 转录组 + WGCNA + 单细胞表达定位的交叉
（RP11-252K23.2 / TRIOBP / TOMM22 / GCAT / MICALL1 / CFDP1 / CTSS / CD1C / SERPINA3 / AQP1 / CLDN5 等），
但证据强度不足以支撑「已鉴定的因果基因」——定位仍为「假设生成」，
Limitations 已如实写明效能不足、单 IV 依赖与假阴性风险。

### 05b 反向 MR 的关键解读（不可表述为「已确立反向因果」）

| 事实 | 含义 |
|---|---|
| 92 个基因全部只有 **1 个 IV** | Wald ratio；Q/Egger/PRESSO/LOO 在统计上不可估计（全 NA），无任何敏感性检验可做 |
| IV 高度聚集：rs4820308（72 个基因）、rs798565（37）、rs2738814（32）、rs4496614（32）、rs1333047（15） | 信号由 **少数几个疾病位点**驱动，而非 92 个独立的基因级证据 |
| 该位点上的 eQTL 属于**邻近基因**（`iv_is_top_eqtl` 对全部 92 行均为 FALSE，见 `reverse_mr_top_eqtl_check.csv`） | 位点级多效（同一区域同时影响疾病风险与邻近基因表达），不支持特定基因→疾病路径 |
| **IV 在该基因自身 eQTL 列表中的排名中位第 303 名**（每个基因共 ~909 个显著 eQTL）；IV 的 P / 该基因最强 eQTL 的 P 中位比值 **1.7e+112**；IV 排在前 5% 的仅 **1/19**（见 `reverse_mr_iv_eqtl_rank.csv`） | 量化了「位点级」程度：疾病 IV 在该基因内部只是一个中等强度的 eQTL，不是驱动该基因表达的主 eQTL |
| 双向对照：**双向均显著 4 个**（CFDP1、GCAT、MICALL1、RP11-252K23.2）、仅反向显著 18、仅正向显著 0 | 两个方向的显著格局高度不对称，符合「同一批位点被两个方向反复检出」的位点级特征 |
| TRIOBP、RP11-252K23.2 同时出现在 SMR 的 FDR 显著集 | 但在 SMR 中**均未通过 HEIDI**（P=0.035 / 0.005）→ LD 驱动 |
| 反向 MR 的 92 个基因与原 150 正向候选仅 6 个重叠 | 故 `mr.max_candidates` 150→250，让正向 MR 覆盖这 92 个基因以做双向对照 |

反向 MR 结局侧用的是从 BESD 提取的**全量** eQTL 汇总统计（`--query 1.0`，127,337,391 行），
不是本地「仅显著」的 eQTLGen 文本文件——后者会造成按结局显著性筛选的条件化偏倚。

> ⚠ **正反向 beta 的符号不能用作方向一致性判据**：正向 beta = Cov(表达, 疾病)/Var(暴露IV)，
> 反向 beta = Cov(表达, 疾病)/Var(暴露IV)，两者是**同一协方差**在两个回归方向上的斜率，
> 符号在代数上必然相同——符号比较不含任何信息。方向性诊断以 **Steiger 检验**为准
> （本次 92 行中 Steiger 判定反向方向更可能 81 行）。

### 05 敏感性检验的 NA 分布（已核实为统计必然，非流程缺陷）

在 385 条主检验（IVW 或 Wald ratio）行中：

| 指标 | NA 行数 | 原因 |
|---|---|---|
| `Q_p`（异质性） | 230 | n_iv=1（145 行，Wald ratio 无异质性检验）+ n_iv=2（85 行，Q 检验自由度不足） |
| `egger_intercept_p` | 260 | 需 ≥3 个 IV；n_iv=3 时另有 25 行因 Egger 不可估 |
| `presso_global_p` | 330 | MR-PRESSO 需 ≥4 个 IV（n_iv≤3 全部不可估） |
| `steiger_correct` | **0** | 已修复：harmonise 后补 `exposure`/`outcome`/`id.exposure`/`id.outcome` + `mr_keep` |
| `loo_min_p` | 165 | n_iv=1（145 行，LOO 无意义）+ n_iv=2 时部分 |

n_iv ≥ 4 的 325 行（多方法行）：Q/Egger/PRESSO/Steiger/LOO **全部非 NA**。

## 目录

```
config/config.yaml      全部参数（阈值/编号/URL）
scripts/00_common.R     日志/下载重试/状态
scripts/01-10_*.R       各模块
scripts/05b_prepare_reverse.R  反向 MR 数据准备（IV 清单 + BESD 全量 eQTL 提取）
scripts/05b_reverse_mr.R       反向 MR 主分析（疾病 → 基因表达）
scripts/06b_smr_summary.R  SMR 汇总 + 整合假设（不重跑 SMR）
scripts/06c_extract_eqtlcat_brain.py  从 eQTL Catalogue 远程提取 GTEx v10 脑区全量 eQTL（按 GRCh38 cis 窗口选 row group）
scripts/06c_fetch_gtex_gene_anchors.py  抓 23 个目标基因的 GRCh38 TSS（Ensembl REST）→ gtex_v10_gene_anchors_grch38.csv
scripts/06c_verify_extraction.py  提取完整性核验（新旧对比 + ground truth 逐一核对）
scripts/06c_extract_eqtlgen_targets.R  抽取目标基因的 eQTLGen 全量记录（全血·未筛选基线）
scripts/06c_gtex_brain_validation.R    脑组织 eQTL 方向性复制 + 共定位复核（脑区 vs 全血对照）
scripts/09_confounder_download.sh  下载 FinnGen R12 混杂表型汇总统计（17 个，幂等）
scripts/09_confounder_check.R      IV × 混杂表型关联检验（rsID 精确匹配 + 等位基因方向对齐）
scripts/09c_prepare_iv_positions.R 生成 IV SNP 的 GRCh37 位置表（09b 的输入；双源交叉校验）
scripts/09b_grch_offset_audit.R    GRCh37→GRCh38 位置偏移审计（量化「必须按 rsID 匹配」的必要性）
scripts/10b_check_report_consistency.R  报告结构一致性检查（表格列数/空单元格/章节顺序/关键数字；退出码非 0 = 有问题）
scripts/run_all.R       主控
results/01_data/        FinnGen manifest+sumstats、eQTLGen 文本+BESD、LD、geo_cache、GSE168704
results/01_data/eQTLGen_full_eqtl_summary.tsv  BESD 全量 eQTL（127,337,391 行 / 14.3 GB，反向 MR 结局侧）
results/01_data/rev_mr_iv_eqtl_effects_full.csv  疾病 IV 位点处的 eQTL 效应量（无显著性筛选）
results/01_data/eqtlcat_brain/  GTEx v10 13 个脑区全量 eQTL（QTD*.csv）+ eqtlgen_full_targets.tsv + gtex_v10_gene_anchors_grch38.csv + 提取完整性证据（ground_truth_*.json / extraction_verification_13tissues.json）
results/02_transcriptomics/  merged_expr.csv / sample_group.csv / candidate_genes_deg.csv
results/03_wgcna/       module_trait_cor.csv / module_hub_genes.csv / GO/KEGG/GSEA/PPI
results/04_ml/          selected_genes.csv / auc_results.csv
results/05_mr/          mr_results_main_fdr.csv / mr_all_with_sensitivity.csv / iv_*.csv
results/05_mr/          reverse_mr_results.csv / reverse_mr_all_with_sensitivity.csv /
                        reverse_vs_forward_mr.csv / reverse_mr_genes.txt / rev_iv_*.csv /
                        reverse_mr_top_eqtl_check.csv / reverse_mr_iv_eqtl_rank.csv /
                        reverse_mr_iv_clustering.csv
results/06_coloc_smr/   coloc_results.csv / smr_heidi_summary.csv / smr_summary_by_outcome.csv /
                        smr_fdr_sig_heidi_fail.csv / integrated_hypothesis.csv
results/06_coloc_smr/   gtex_brain_direction_replication.csv / gtex_brain_replication_summary.csv /
                        gtex_brain_coloc.csv / gtex_brain_coloc_locus_summary.csv /
                        eqtlgen_blood_unfiltered_coloc.csv / brain_vs_blood_coloc_comparison.csv
results/07_singlecell/  candidate_gene_celltype_expression.csv / gene_localization_pass.csv
results/09_confounder/  confounder_iv_assoc.csv / confounder_snp_summary.csv /
                        confounder_gene_summary.csv / confounder_flagged_genes.csv /
                        confounder_by_trait.csv / confounder_significant_detail.csv /
                        confounder_locus_summary.csv / confounder_summary.csv /
                        confounder_direction_stability.csv / confounder_shared_snp_direction.csv
results/01_data/        confounders/finngen_R12_*.gz（17 个混杂表型汇总统计）
results/09_drug_docking/ dgidb_interactions.csv / enrichr_DSigDB.csv / docking_results.csv
results/99_report/      FINAL_REPORT.md
logs/pipeline_state.csv 各阶段状态
```

## 风险预案（方案 §6）

- **eQTLGen 服务器 503** → 本地已有完整副本（10,507,664 行），不依赖网络
- **找不到人类 PHH 转录组** → MR 为主线，转录组用出血性脑损伤替代并在局限中说明
- **MR 效能不足** → 报告病例数；阴性如实写；以 G6_HCCOMM 亚组 + SAH/ICH 背景终点补充
- **审稿人要实验验证** → 计算层面三重验证（独立数据集方向一致性 / coloc / SMR+HEIDI）+ HPA；Limitations 直说；留 qPCR/WB 预案
- 期刊定位：Frontiers Neurol/Genet、BMC Neurology、World Neurosurgery、Neurosurgical Review

## 已知局限（写作时必须写进 Limitations）

1. **反向 MR 已实施（`scripts/05b_reverse_mr.R`），但其结果不可作因果证据**——92 个基因的反向 MR 每个仅 1 个 IV，Q/Egger/PRESSO/LOO 全部不可估计（NA）；22 个 FDR 显著结果由 1–2 个疾病位点（rs4820308、rs2738814）驱动，且 eQTL 属于邻近基因而非该基因自身最强 cis-eQTL → 属**位点级信号**，需更大样本与多 IV 数据复核。
2. **混杂检验已用 FinnGen R12 同源汇总统计完成（`scripts/09_confounder_check.R`），未使用 PhenoScanner**——PhenoScanner 主机在本机不可达（curl 全部端点返回 `000`，WebFetch 返回 `502`），且其 API 需注册 token。替代方案与结局同源、同祖源、同 GRCh38 且按 rsID 精确匹配，但混杂因子集合是**预设的 17 个**，不是 PhenoScanner 的全量扫描，**不能排除未纳入表型的残余混杂**。**结果**：364 个受检的正向 cis-eQTL IV SNP 中 15 个显著关联；其中 RP11-252K23.2 / CFDP1 / TRIOBP / H1F0 / BCAR1 的混杂 IV 全部落在已知的两个多基因共享位点内（chr16 rs2738814、chr22 rs4820308）→「混杂关联」与「位点级归因受限」是同一现象的两面。**方向判定经稳定性检验后大幅收敛**：折叠到 (gene,SNP,表型) 层面只剩 28 个独立单元（140 行里的 5 个疾病结局是伪重复），方向跨结局一致的仅 8/28，**20/28 随结局翻转**（混杂 beta 固定、疾病 beta 变号）→ **只有 RP11-252K23.2** 构成方向性混杂证据，其余（CFDP1/BCAR1/H1F0/TRIOBP）方向不稳，不能作方向性证据；且「混杂 vs 暴露」的方向判定在共享 SNP 上随基因归属翻转，该轴无法独立于基因做混杂判定。
3. **共定位为验证性分析**，候选上限 60（`coloc_smr.coloc.max_candidates`，MR 显著基因强制纳入不受限），非全基因组扫描。
4. **MR 候选上限 250**（`mr.max_candidates`）——3,117 个 DEG 全跑需数十小时；截断规则：先验基因 ∪ 反向 MR 基因 ∪ 方向一致基因 ∪ 按 \|logFC\| 排名的 DEG。扩容原因：反向 MR 的 92 个基因与原 150 候选仅 6 个重叠，不扩容则正向/反向无法做 beta 符号对照（方向性检验的核心）。
5. **单细胞为小鼠胚胎/成年脉络丛**，非人类 PHH；人→鼠同源映射用 NCBI HomoloGene build68，结果仅作细胞类型定位提示。
6. **ML 模块仅作特征优先排序**，小样本下不做诊断价值主张（方案预设）。
7. **对接仅说明潜在可成药性**——盒子为几何中心而非口袋定位，未做共晶配体重对接 RMSD 验证与 MD 复核。
8. **WGCNA 的 module-trait 相关为跨数据集 Fisher-z meta**（因单数据集样本量小、且合并矩阵存在残余批次效应），已在 `module_trait_cor_by_dataset.csv` 保留原始分层相关以便复核。
9. **三条遗传学路径的证据强度极不均衡**——正向 MR 得到 5 条 FDR 显著（GCAT、MICALL1、CFDP1、RP11-252K23.2、TOMM22），但其中 **3 条只有 1 个 IV**（MICALL1、RP11-252K23.2、TOMM22），Q/Egger/PRESSO/LOO 在统计上不可估计；只有 GCAT（5 IV）与 CFDP1（4 IV）有完整敏感性检验且均通过（Q_p=0.857/0.741，Egger 0.736/0.461，PRESSO 0.598/0.568）。coloc 的 2 条强共定位（RP11-252K23.2→SAH PP4=0.993、TRIOBP→脑积水 PP4=0.967）**恰好是 SMR 中未通过 HEIDI 的那两个基因**（HEIDI P=0.005 / 0.035）——coloc 的 PP4 与 SMR 的 HEIDI 对同一区域给出方向相反的解读（前者支持共因果，后者提示 LD 驱动），不能只取其一。FinnGen 脑积水病例数有限（2,897；亚组 753/544），MR 效能不足产生假阴性的可能性高；结论因此定位为假设生成，不得表述为「已鉴定的因果基因」。
10. **SMR 的 2 条 FDR 显著信号均未通过 HEIDI**——TRIOBP（脑积水，p_SMR=2.44e-8 / FDR=9.6e-4 / HEIDI P=0.035）与 RP11-252K23.2（SAH，p_SMR=7.63e-14 / FDR=6.0e-9 / HEIDI P=0.005），均提示 LD 驱动而非共因果，已按规则剔除。交通性/梗阻性脑积水与 ICH 结局 FDR 显著 0 条。
11. **eQTL 主证据来自全血（eQTLGen Phase I, n=31,684）**，与脉络丛/室管膜局部表达可能不完全一致。**已用脑组织 eQTL（GTEx v10，13 个脑区）独立复核**（见上方「06c 脑组织 eQTL 验证」行与 `results/99_report/FINAL_REPORT.md` §3.5）：RP11-252K23.2→SAH 在 13/13 个脑区复现（PP4 最高 0.990 vs 全血基线 0.993），TRIOBP→脑积水在 11/13 个脑区复现（最高 0.957 vs 0.967），方向性复制一致率 72.7%。**但**：GTEx 脑区样本量仅 180–298（v8 更低，为 114–209），远小于 eQTLGen 全血的 31,684，**脑区阴性结果只能解读为检出力不足，不能作否证**；且 GTEx 脑区**不含脉络丛/室管膜本身**，最贴近病理部位的组织仍未被覆盖。
11b. **脑区共定位的位点级归因受限**——§3.5 的 5 个显著组合只对应 **2 个独立 GWAS 位点**：chr16 rs2738814（P=9.56e-15，被 BCAR1 + RP11-252K23.2 共享）与 chr22 rs4820308（P=1.36e-08，被 GCAT + H1F0 + TRIOBP 共享）。**没有任何单基因窗口**（`attribution` 全为 `shared_2_3_genes`），因此高 PP4 只能支持「该**位点**上的 eQTL 信号与该**疾病**共定位」，**不能**归因到 RP11-252K23.2 或 TRIOBP 这一个特定基因。该判读与 SMR 的 HEIDI 结论（两基因均未通过，提示 LD 驱动）方向一致。
11c. **脑区 eQTL 提取器曾真实丢数据，2026-11-16 已修正并重验**——旧实现用 eQTLGen 的 **GRCh37** 位点窗口筛 eQTL Catalogue 的 **GRCh38** parquet row group，跨版本坐标偏移导致整段 row group 被跳过（cortex chr16+chr22 的 96 个 row group 只选中 72 个，**漏 45 个**；抽 300 个「缺失」TRIOBP rsID 直查远程 parquet，**74 个确实存在且基因归属正确**）。此前「已核验无损」的结论**是错的**——它只查了目标 IV 所在的窄窗口，而丢失恰好发生在窗口**之外**。现改用 Ensembl REST 的 **GRCh38 TSS**（TSS ±1 Mb）按染色体分别判定 row group 位置相交，并修正 NOL12 已撤销的 Ensembl ID（旧实现该基因**整基因 0 行**）。修正后与「读全 chr16+chr22 全部 row group」的 ground truth 逐一核对，cortex **19/19** 基因的不同 rsID 数**完全一致**；13 个脑区重跑后新增 87,718 行、**丢失 0 行**，每个基因的 top eQTL（除新增的 NOL12 外）完全不变 → **coloc 的信号来源与全部结论未被破坏**（位点级汇总表与修正前逐值相同）。
12. **单细胞定位规则含最小细胞数门槛**（n_cells ≥ 50）——避免 1–2 个细胞的小 cluster 因 pct_exp=1 被误判为「定位」；代价是低丰度、细胞类型特异的基因可能被漏检。
13. **PHH 无人类特异性大样本转录组**，候选基因来自出血性脑损伤替代数据；纯计算研究，所有结果均为假设生成性质，需湿实验验证（qPCR/WB/原位杂交）。
13b. **跨基因组版本比对的残余风险**——eQTLGen 为 GRCh37、FinnGen R12 与 eQTL Catalogue 为 GRCh38，实测 367 个 IV SNP 的坐标偏移中位 371 kb、最大 2.87 Mb（见「基因组版本偏移审计」与最终报告 §3.7）。本项目所有跨库比对均按 rsID 精确匹配，但 rsID 本身在极端情况下可能存在多位置或等位基因不一致，需在湿实验阶段用目标区域原始测序/表达数据复核关键位点（rs2738814、rs4820308）。
