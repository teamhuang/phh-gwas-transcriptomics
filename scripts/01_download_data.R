#!/usr/bin/env Rscript
# ============================================================
# 01_download_data.R
# 下载：FinnGen 结局（已核实）、GTEx v8 eQTL、SMR BESD/LD、SMR 二进制
# 并尝试 eQTLGen（官方服务器 2026-11 时点 503，写入回退清单）
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)) ) %||% ".",
                 "00_common.R"))

suppressPackageStartupMessages({ library(data.table) })

data_dir <- ensure_dir(ROOT, CFG$paths$data)
update_state("01_download", "START")

# ------------------------------------------------------------
# 1. FinnGen R12 manifest（已核实存在）+ 目标终点
# ------------------------------------------------------------
manifest_path <- file.path(data_dir, "finngen_R12_manifest.tsv")
if (!file.exists(manifest_path)) {
  ok <- download_retry(CFG$genetic$outcome$finngen_manifest_url, manifest_path)
  stopifnot(ok)
}
manifest <- fread(manifest_path)
log_msg("FinnGen R12 manifest: ", nrow(manifest), " 终点")

# 核实目标终点并记录病例数
targets <- unlist(CFG$genetic$outcome$endpoints)
checks <- manifest[phenocode %in% targets,
                   .(phenocode, phenotype, num_cases, num_controls)]
fwrite(checks, file.path(data_dir, "endpoint_case_counts.csv"))
log_msg("终点核实:\n", paste(capture.output(print(checks)), collapse = "\n"))

for (ep in unique(c(targets, "G6_HCCOMM", "G6_HCOBSTR"))) {
  url <- gsub("\\{endpoint\\}", ep, CFG$genetic$outcome$finngen_sumstat_url_template)
  dest <- file.path(data_dir, paste0("finngen_R12_", ep, ".gz"))
  if (nrow(manifest[phenocode == ep]) == 0) { log_warn("终点不存在: ", ep); next }
  nc <- manifest[phenocode == ep]$num_cases
  if (nc < CFG$genetic$outcome$min_case) log_warn("病例数不足 (", nc, "): ", ep, " 仅作探索")
  download_retry(url, dest, tries = 3)
}

# ------------------------------------------------------------
# 2. GTEx v8 cis-eQTL（已核实 storage 路径，1.56 GB）
#    仅在需要脑组织 eQTL 时解包对应组织
# ------------------------------------------------------------
gtex_tar <- file.path(data_dir, "GTEx_Analysis_v8_eQTL.tar")
gtex_size <- 1562828800  # 已核实 Content-Length
ok_gtex <- download_retry(
  "https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL.tar",
  gtex_tar, tries = 3, timeout = 3600, expected_size = gtex_size)
if (!ok_gtex) log_warn("GTEx v8 下载失败，已记录手动 URL")

# GTEx lite BESD（SMR 用，westlake 源已核实）
gtex_lite <- file.path(data_dir, "GTEx_V8_cis_eqtl_summary_lite.tar")
download_retry("https://yanglab.westlake.edu.cn/data/SMR/GTEx_V8_cis_eqtl_summary_lite.tar",
               gtex_lite, tries = 3, timeout = 1800)

# ------------------------------------------------------------
# 3. SMR 1000G EUR LD（westlake 源已核实）
# ------------------------------------------------------------
download_retry("https://yanglab.westlake.edu.cn/data/SMR/EUR.tar.gz",
               file.path(data_dir, "SMR_EUR_ld.tar.gz"), tries = 3, timeout = 1800)

# ------------------------------------------------------------
# 4. eQTLGen cis-eQTL（molgenis 服务器 503 → 记录回退）
# ------------------------------------------------------------
eqtlgen_urls <- c(
  "https://molgenis26.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/2019-01-31-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz",
  "https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"
)
eqtlgen_dest <- file.path(data_dir, "eQTLGen_cis_significant.txt.gz")
eqtlgen_ok <- FALSE
for (u in eqtlgen_urls) {
  eqtlgen_ok <- download_retry(u, eqtlgen_dest, tries = 1, timeout = 1800)
  if (eqtlgen_ok) break
}
if (!eqtlgen_ok) {
  log_warn("eQTLGen 服务器当前不可用；备选：IEU OpenGWAS eqtl-a2 (eQTLGen 镜像) 脚本 05 会自动回退")
  # IEU 镜像 id: eqtl-a2 = eQTLGen blood cis-eQTL（TwoSampleMR extract_instruments(outcomes="eqtl-a2") 可直接取）
  fwrite(data.table(pkg = "eQTLGen", ieu_id = "eqtl-a2", note = "eQTLGen blood cis-eQTL IEU 镜像"),
         file.path(data_dir, "eqtlgen_ieu_fallback.csv"))
}

# ------------------------------------------------------------
# 5. pQTL（deCODE 索引页核实；UKB-PPP 需 Synapse 账号 → 生成指引）
# ------------------------------------------------------------
fwrite(data.table(
  source = c("deCODE", "UKB-PPP"),
  url = c("https://www.decode.com/summarydata/",
          "https://www.synapse.org/#!Synapse:syn51365588"),
  note = c("下载 Ferkingstad 2021 血浆 pQTL 汇总统计（按染色体分文件）",
           "Sun 2023 UKB-PPP；需免费 Synapse 账号后浏览器下载 sun2023_b.csv")
), file.path(data_dir, "pqtl_manual_download.csv"))

# ------------------------------------------------------------
# 6. 解压 SMR EUR LD 参考
#
# 解压到 results/01_data/ —— tarball 内自带 EUR/ 前缀，解包后即
# results/01_data/EUR/EUR_chr*.besd，这正是 06_coloc_smr.R 使用的目录。
# （旧实现解到 SMR_LD/，产生一份 8.3 GB 的重复副本，且没有任何脚本读它。）
# ------------------------------------------------------------
ld_tar <- file.path(data_dir, "SMR_EUR_ld.tar.gz")
if (file.exists(ld_tar) && file.size(ld_tar) > 1e6) {
  if (!dir.exists(file.path(data_dir, "EUR"))) {
    untar(ld_tar, exdir = data_dir)
  }
  log_msg("SMR EUR LD 就绪: ",
          paste(list.files(file.path(data_dir, "EUR"), pattern = "\\.besd$")[1:5], collapse = ", "))
}

update_state("01_download", "DONE", paste("FinnGen 终点:", paste(targets, collapse = "/")))
log_msg("=== 01_download_data 完成 ===")
