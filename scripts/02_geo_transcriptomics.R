#!/usr/bin/env Rscript
# ============================================================
# 02_geo_transcriptomics.R
# GEO 候选核实 + DEG 分析
#
# 2026-11-13 实测修正：
#   1. 自动分组列识别不可靠 → 改为 config 中显式声明 group_col + 正则映射，
#      并在输出中记录每组的样本数供核对。
#   2. collapse_dup 原有 bug（by=sym 后列名错位）→ 重写。
#   3. 对照方向不再靠字典序猜测 → 由 config 的 case_pattern/regex 显式指定。
#   4. 新增两个更贴近 PHH 的数据集（已核实物种/组织/分组/n）：
#        GSE121867 —— 人 CSF（IVH，含脑积水/VP 分流信息），最相关
#        GSE110226 —— 人脉络丛组织（AD/FTD/HD vs 正常对照）
#      原 GSE13353 / GSE54083 / GSE122897（动脉瘤壁）保留为出血上游证据。
#      GSE36791 实为「破裂动脉瘤外周血」（非 TBI），仅作血液层面的出血参考。
#   5. 输出 merged_expr.csv + sample_group.csv（供 03 WGCNA / 04 ML 使用）。
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

suppressPackageStartupMessages({
  library(GEOquery); library(limma); library(data.table)
  library(sva); library(clusterProfiler); library(org.Hs.eg.db)
  library(AnnotationDbi)
})

set_seed()
out <- ensure_dir(ROOT, CFG$paths$transcriptomics)
update_state("02_transcriptomics", "START")

incl <- CFG$transcriptomics$inclusion
deg_cfg <- CFG$transcriptomics$deg

# ------------------------------------------------------------
# 0. GEO DataSets 检索
# ------------------------------------------------------------
esearch_geo <- function(term, retmax = 50) {
  base <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
  u1 <- sprintf("%sesearch.fcgi?db=gds&term=%s&retmax=%d&retmode=json",
                base, utils::URLencode(term), retmax)
  ids <- tryCatch(jsonlite::fromJSON(u1)$esearchresult$idlist, error = function(e) character(0))
  if (length(ids) == 0) return(data.table())
  u2 <- sprintf("%sesummary.fcgi?db=gds&id=%s&retmode=json", base, paste(ids, collapse = ","))
  s <- tryCatch(jsonlite::fromJSON(u2)$result, error = function(e) NULL)
  if (is.null(s)) return(data.table())
  rbindlist(lapply(ids, function(i) {
    x <- s[[i]]
    data.table(uid = i, accession = x$accession, title = x$title,
               organism = x$taxon, gtype = x$gtype, n_samples = x$n_samples,
               summary = substr(x$summary, 1, 300))
  }), fill = TRUE)
}

search_out <- list()
for (i in seq_along(CFG$transcriptomics$geo_search_terms)) {
  t <- CFG$transcriptomics$geo_search_terms[i]
  log_msg("GEO 检索 ", i, "/", length(CFG$transcriptomics$geo_search_terms), ": ", t)
  search_out[[i]] <- esearch_geo(t)
  Sys.sleep(1)
}
search_all <- rbindlist(search_out, fill = TRUE)
if (nrow(search_all) > 0) {
  search_all <- search_all[!duplicated(accession)]
  fwrite(search_all, file.path(out, "geo_search_results.csv"))
  log_msg("GEO 检索共 ", nrow(search_all), " 个候选系列（geo_search_results.csv）")
}

# ------------------------------------------------------------
# 1. 载入候选 GSE
# ------------------------------------------------------------
load_gse <- function(gse_id) {
  log_msg("==== 核实 ", gse_id, " ====")
  # getGPL=TRUE 才会带上平台注释（GeneSymbol 列）——getGPL=FALSE 时 fData 无列，
  # 只能拿到探针 ID（ILMN_xxx / 209941_AT / 100121619_TGI_at），无法做 symbol 级分析。
  # 本地缓存：把 series matrix 存到 results/01_data/geo_cache/，重跑不再走网络。
  cache_dir <- file.path(ROOT, CFG$paths$data, "geo_cache")
  ensure_dir(cache_dir)
  sm <- file.path(cache_dir, paste0(gse_id, "_series_matrix.txt.gz"))
  gpl <- file.path(cache_dir, paste0(gse_id, "_GPL.txt.gz"))
  gset <- NULL
  if (file.exists(sm)) {
    gset <- tryCatch({
      g <- getGEO(filename = sm, getGPL = FALSE)
      if (is.list(g) && !inherits(g, "ExpressionSet")) g[[1]] else g
    }, error = function(e) { log_warn(gse_id, ": 本地缓存读取失败，重新下载"); NULL })
  }
  if (is.null(gset)) {
    gset <- tryCatch(getGEO(gse_id, GSEMatrix = TRUE, getGPL = TRUE),
                     error = function(e) {
                       log_warn(gse_id, ": 带 GPL 下载失败（", conditionMessage(e), "）")
                       NULL
                     })
    if (is.null(gset)) {
      # 重试：先只拿 series matrix（缓存已存在时更快），再单独下载 GPL 注释
      gset <- tryCatch(getGEO(gse_id, GSEMatrix = TRUE, getGPL = FALSE),
                       error = function(e2) { log_err(gse_id, " 获取失败: ", conditionMessage(e2)); NULL })
      if (!is.null(gset)) {
        log_warn(gse_id, ": GPL 注释下载失败，该数据集只能保留探针 ID，无法做 symbol 分析")
      }
    }
    if (!is.null(gset)) {
      # 落盘缓存（series matrix + GPL 注释）
      try({
        src_sm <- list.files(tempdir(), paste0(gse_id, "_series_matrix.txt.gz$"),
                            full.names = TRUE, recursive = TRUE)
        if (length(src_sm)) file.copy(src_sm[1], sm, overwrite = TRUE)
        # GPL 注释表（平台 → 探针 → Gene symbol），GEOquery 下载最稳
        gpl_id <- attr(gset[[1]], "annotation")
        if (!is.na(gpl_id) && gpl_id != "" && !file.exists(gpl)) {
          gpl_path <- file.path(ROOT, CFG$paths$data, "geo_cache", paste0(gpl_id, "_GPL.txt.gz"))
          if (!file.exists(gpl_path)) {
            try({
              tbl <- getGEO(gpl_id, AnnotGPL = TRUE)
              fwrite(as.data.table(Table(tbl)), gpl_path, sep = "\t", compress = "gzip")
            }, silent = TRUE)
          }
          if (file.exists(gpl_path)) file.copy(gpl_path, gpl, overwrite = TRUE)
        }
      }, silent = TRUE)
    }
  }
  if (is.null(gset)) return(NULL)
  es <- if (inherits(gset, "ExpressionSet")) gset else gset[[1]]
  meta <- data.table(gse = gse_id, organism = attr(es, "organism"),
                     platform = attr(es, "annotation"), n_samples = ncol(es))
  log_msg(gse_id, " | ", meta$organism, " | ", meta$platform, " | n=", meta$n_samples)
  list(es = es, meta = meta, gpl_map = load_gpl_map(meta$platform))
}

# 读取本地缓存的 GPL 注释表 → 「探针 ID → symbol」映射
load_gpl_map <- function(gpl_id) {
  gp <- file.path(ROOT, CFG$paths$data, "geo_cache", paste0(gpl_id, "_GPL.txt.gz"))
  if (!file.exists(gp)) return(NULL)
  d <- tryCatch(fread(gp, showProgress = FALSE), error = function(e) NULL)
  if (is.null(d) || !nrow(d)) return(NULL)
  id_col <- intersect(c("ID", "id"), names(d))
  sym_col <- intersect(c("Gene symbol", "GeneSymbol", "Symbol", "gene_assignment"), names(d))
  if (!length(id_col) || !length(sym_col)) return(NULL)
  m <- data.table(id = as.character(d[[id_col[1]]]), sym = as.character(d[[sym_col[1]]]))
  m <- m[!is.na(sym) & nzchar(sym) & sym != "---"]
  m[, sym := sub("\\s*///.*$", "", sym)]   # 多基因探针取第一个
  m <- unique(m, by = "id")
  log_msg("GPL 注释表 ", gpl_id, ": ", nrow(m), " 条探针→symbol 映射")
  m
}

# 从 fData 提取 gene symbol
# gpl_map: 可选的「探针 ID → symbol」表（本地缓存的 GPL 注释），
#          用于 fData 无 symbol 列的情况（getGPL=FALSE 或本地缓存命中时）
expr_to_symbol <- function(es, gpl_map = NULL) {
  f <- tryCatch(fData(es), error = function(e) NULL)
  syms <- NULL
  if (!is.null(f) && ncol(f) > 0) {
    # 优先 GeneSymbol / gene_assignment（精确匹配），再退到模糊匹配
    sym_col <- intersect(c("GeneSymbol", "gene_assignment", "GENE_SYMBOL", "Symbol",
                           "Gene symbol", "ILMN_Gene"),
                         colnames(f))
    if (!length(sym_col))
      sym_col <- grep("symbol|gene_assignment", colnames(f), ignore.case = TRUE, value = TRUE)
    if (length(sym_col) > 0) {
      syms <- as.character(f[[sym_col[1]]])
      # "A /// B" 多基因探针 → 取第一个非空
      if (any(grepl("//", syms, fixed = TRUE))) {
        syms <- vapply(strsplit(syms, "//"), function(x) {
          x <- trimws(x); x <- x[nzchar(x) & x != "---" & !is.na(x)]
          if (length(x)) x[1] else NA_character_
        }, character(1))
      }
    }
  }
  # fData 无 symbol 列 → 用本地缓存的 GPL 注释表按探针 ID 映射
  if (is.null(syms) && !is.null(gpl_map) && nrow(gpl_map)) {
    probe <- featureNames(es)
    syms <- gpl_map$sym[match(probe, gpl_map$id)]
    log_msg("用本地 GPL 注释表映射 symbol: ", sum(!is.na(syms)), "/", length(probe))
  }
  # 关键：若仍无 symbol，featureNames 是探针 ID（ILMN_xxx / 209941_AT / ...），
  # 绝不能当作 symbol 用——否则合并矩阵的交集恒为 0。
  if (is.null(syms)) {
    fn <- featureNames(es)
    if (!any(grepl("^[A-Z][A-Z0-9\\-]*$", fn))) {
      log_warn("无法映射 gene symbol（fData 无列且无 GPL 注释缓存），放弃该数据集的 symbol 映射")
      return(list(expr = exprs(es)[0, , drop = FALSE], sym = character(0)))
    }
    syms <- fn
  }
  syms <- upper_sym(syms)
  keep <- !is.na(syms) & nzchar(syms) & syms != "NA" & syms != "---"
  if (!any(keep)) {
    log_warn("未能从 fData 提取 gene symbol（fData 列: ",
             paste(colnames(f %||% data.frame()), collapse = "|"), "）")
  }
  list(expr = exprs(es)[keep, , drop = FALSE], sym = syms[keep])
}

# 同一 symbol 多探针 → 取平均表达（修正原实现的列错位 bug）
collapse_dup <- function(em, syms) {
  d <- data.table(sym = syms)
  d <- cbind(d, as.data.table(em))
  out <- d[, lapply(.SD, mean), by = sym, .SDcols = setdiff(names(d), "sym")]
  m <- as.matrix(out[, setdiff(names(out), "sym"), with = FALSE])
  rownames(m) <- out$sym
  m
}

# ---- 表达量纲检测与 log2 转换 --------------------------------------------
# GEO 的 series matrix 并不都是 log2 值：
#   GSE110226 / GSE54083 上限 ~15-19（已 log2）
#   GSE13353（上限 21385）/ GSE36791（上限 63651）是原始荧光强度（线性）
# 若不转换直接做 limma，logFC 会变成线性差值（本项目实测出现 3651 / 12513），
# 阈值 abs(logFC)>1 会被整批样本「信号」淹没，产生数千个假 DEG。
# 判据：表达矩阵 99% 分位数 > 100 → 判定为线性尺度，做 log2(x+1)。
detect_scale <- function(m) {
  v <- as.numeric(m)
  v <- v[is.finite(v)]
  if (!length(v)) return("unknown")
  q99 <- unname(quantile(v, 0.99, na.rm = TRUE))
  if (q99 > 100) "linear" else "log2"
}

log_transform_if_needed <- function(m, gid) {
  sc <- detect_scale(m)
  if (sc == "linear") {
    fin <- as.numeric(m); fin <- fin[is.finite(fin)]
    q99 <- unname(quantile(fin, 0.99, na.rm = TRUE))
    log_msg(gid, ": 检出线性强度量纲（99% 分位=", round(q99, 1),
             "）→ 施加 log2(x+1)")
    m2 <- log2(m + 1)
    attr(m2, "scale_converted") <- TRUE
    return(m2)
  }
  attr(m, "scale_converted") <- FALSE
  m
}

# ---- 样本间分布归一化（quantile）----------------------------------------
# GSE13353 各样本中位数 13.3–16.2、Q90 91.8–160.9，说明样本间仍有明显漂移。
# limma 的 lmFit 不做归一化，未归一化的数据会让 logFC 混入技术变异。
normalize_within_dataset <- function(m, gid) {
  cm <- apply(m, 2, median, na.rm = TRUE)
  if (max(cm) - min(cm) < 0.5) return(m)   # 分布已一致，跳过
  log_msg(gid, ": 样本间分布不齐（中位数 ", round(min(cm), 2), "–", round(max(cm), 2),
           "）→ quantile 归一化")
  # quantile 归一化要求无 NA（GSE36791 探针矩阵含 NA）
  if (anyNA(m)) {
    gm <- mean(m, na.rm = TRUE)
    if (!is.finite(gm)) gm <- 0
    m[is.na(m)] <- gm
  }
  m2 <- normalizeBetweenArrays(m, method = "quantile")
  m2
}

# ---- RNA-seq 原始 counts 载入（GSE122897 的 series matrix 为 0 行，数据在补充文件）----
# 补充文件为 HTSeq raw counts（Ensembl 71 gene ID × 样本），需：
#   1) ENSG→SYMBOL 映射；2) CPM/log2 归一化（limma 对 counts 直接用 voom）
load_raw_counts <- function(gse_id, es) {
  # 优先用已下载的本地文件（getGEOSuppFiles 会放到 <ROOT>/<GSE>/ 下）
  sdir <- file.path(ROOT, gse_id)
  local_f <- list.files(sdir, "\\.(txt|csv|tsv)(\\.gz)?$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (!length(local_f)) {
    supp <- tryCatch(getGEOSuppFiles(gse_id, makeDirectory = TRUE, baseDir = ROOT),
                     error = function(e) { log_warn(gse_id, ": 补充文件下载失败: ", conditionMessage(e)); NULL })
    if (is.null(supp) || !nrow(supp)) return(NULL)
    local_f <- supp$fpath
  }
  cf <- local_f[grep("count", tolower(basename(local_f)))]
  if (!length(cf)) cf <- local_f
  if (!length(cf)) { log_warn(gse_id, ": 未找到 counts 补充文件"); return(NULL) }
  cnt <- fread(cf[1], showProgress = FALSE)
  ens <- as.character(cnt[[1]])
  cnt[[1]] <- NULL
  m <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = ens, keytype = "ENSEMBL",
                                               column = "SYMBOL", multiVals = "first"))
  ok <- !is.na(m) & nzchar(m)
  log_msg(gse_id, ": raw counts ", nrow(cnt), " ENSG → ", sum(ok), " 可映射 symbol")
  if (sum(ok) < 100) return(NULL)
  cm <- as.matrix(cnt[ok, , drop = FALSE])
  rownames(cm) <- toupper(m[ok])
  # CPM + log2（与 limma  microarray 端可比的量纲；随后走 voom 风格处理）
  lib <- colSums(cm)
  cpm <- sweep(cm, 2, lib, "/") * 1e6
  list(counts = cm, logexpr = log2(cpm + 1), sample_ids = colnames(cm))
}

# counts 型数据的 limma-voom 流程
run_voom_deg <- function(cm, grp, gid, lfc_th) {
  design <- model.matrix(~ 0 + grp)
  colnames(design) <- levels(grp)
  v <- voom(cm, design, plot = FALSE)
  fit <- lmFit(v, design)
  contr <- makeContrasts(case - control, levels = design)
  fit2 <- eBayes(contrasts.fit(fit, contr))
  tt_df <- topTable(fit2, number = Inf, adjust.method = "BH")
  tt <- data.table(gene = rownames(tt_df), as.data.table(tt_df))
  tt[, dataset := gid]
  tt[, contrast := "case-control"]
  deg <- tt[adj.P.Val < deg_cfg$adj_p & abs(logFC) > lfc_th,
            .(gene, logFC, adj.P.Val, P.Value, dataset, contrast)]
  list(deg = deg, tt = tt)
}

results_deg <- list(); meta_all <- list(); expr_frames <- list(); grp_rows <- list()

for (cand in CFG$transcriptomics$candidate_gse) {
  gid <- cand$id
  obj <- load_gse(gid)
  if (is.null(obj)) { meta_all[[gid]] <- data.table(gse = gid, status = "download_failed"); next }
  es <- obj$es
  pd <- pData(es)
  obj$pd_full <- pd   # 保留原始 pData（剔除第三组后仍需回溯样本标题）

  meta_all[[gid]] <- cbind(obj$meta, expected = cand$expected,
                           confidence = cand$confidence, role = cand$role,
                           status = "loaded")

  # ---- 显式分组 ----
  gcol <- cand$group_col
  if (is.null(gcol) || !gcol %in% colnames(pd)) {
    log_warn(gid, ": 指定的分组列不可用（", gcol, "），实际列: ",
             paste(colnames(pd), collapse = " | "))
    fwrite(pd, file.path(out, paste0(gid, "_pData_for_review.csv")))
    meta_all[[gid]]$status <- "no_group_col"
    next
  }
  raw <- as.character(pd[[gcol]])

  # 情形 A：分组信息直接写在 sample title 里
  if (is.null(cand$case_pattern)) {
    log_warn(gid, ": 缺少 case_pattern（样本标题分组），需人工指定")
    fwrite(pd, file.path(out, paste0(gid, "_pData_for_review.csv")))
    meta_all[[gid]]$status <- "need_manual_group"
    next
  }
  is_case <- grepl(cand$case_pattern, raw, ignore.case = TRUE)

  # 若配置了 control_pattern，则只保留明确匹配 case 或 control 的样本
  # （否则第三组如「浅表颞动脉」「未知破裂状态」会被误当作对照）
  if (!is.null(cand$control_pattern)) {
    is_ctrl <- grepl(cand$control_pattern, raw, ignore.case = TRUE)
    keep_s <- is_case | is_ctrl
    if (!all(keep_s)) {
      log_msg(gid, ": 剔除 ", sum(!keep_s), " 个不属于 case/control 的样本（",
              paste(sort(unique(raw[!keep_s])), collapse = " | "), ")")
      es <- es[, keep_s]; pd <- pd[keep_s, , drop = FALSE]; raw <- raw[keep_s]
      is_case <- is_case[keep_s]
    }
  }

  if (!any(is_case) || all(is_case)) {
    log_warn(gid, ": case_pattern '", cand$case_pattern, "' 未匹配到恰好两组")
    fwrite(pd, file.path(out, paste0(gid, "_pData_for_review.csv")))
    meta_all[[gid]]$status <- "pattern_no_two_groups"
    next
  }
  grp <- factor(ifelse(is_case, "case", "control"), levels = c("control", "case"))
  tb <- table(grp)
  log_msg(gid, ": 分组 (", gcol, ") → case=", tb[["case"]], " control=", tb[["control"]])

  if (any(tb < incl$min_samples_per_group)) {
    log_warn(gid, ": 组样本量不足 (", paste(names(tb), tb, collapse = " / "), ")，舍弃（纳入规则）")
    meta_all[[gid]]$status <- "excluded_min_samples"
    next
  }
  if (any(tb < 10)) log_warn(gid, ": 有组 <10 例，log2FC 阈值放宽至 ", deg_cfg$log2fc_relaxed)

  lfc_th <- if (min(tb) < 10) deg_cfg$log2fc_relaxed else deg_cfg$log2fc

  # ---- 取表达矩阵：优先 series matrix；为空则回退到 raw counts 补充文件 ----
  prep <- expr_to_symbol(es, obj$gpl_map)
  use_counts <- FALSE
  if (nrow(prep$expr) == 0 || ncol(prep$expr) == 0) {
    # 区分两种「空」：表达矩阵本身为空（→ 试 raw counts）
    #                  vs 表达矩阵有数据但无法映射 symbol（→ 直接舍弃）
    if (nrow(exprs(es)) > 0 && ncol(exprs(es)) > 0) {
      log_warn(gid, ": 无法把探针映射为 gene symbol（GPL 注释缺失），舍弃该数据集")
      meta_all[[gid]]$status <- "no_symbol_mapping"
      next
    }
    log_msg(gid, ": series matrix 表达矩阵为空 → 尝试 raw counts 补充文件")
    rc <- load_raw_counts(gid, es)
    if (is.null(rc)) {
      log_warn(gid, ": 无可用表达数据，舍弃")
      meta_all[[gid]]$status <- "no_expression_data"
      next
    }
    # 补充文件列名（样本标题）需与 pData 分组对应：按 pData 顺序对齐。
    # 注意：pData 在剔除第三组样本后已被子集化，标题不再与 counts 列名一一对应，
    # 所以要先用「原始 pData 标题 → 当前保留样本」的映射。
    cnt <- rc$counts
    raw_titles <- obj$pd_full$title
    idx <- match(colnames(cnt), raw_titles)
    if (any(is.na(idx))) {
      log_warn(gid, ": counts 列名与 pData 标题无法对齐（",
               sum(is.na(idx)), "/", length(idx), " 列），舍弃")
      meta_all[[gid]]$status <- "sample_name_mismatch"
      next
    }
    # 保留当前 case/control 子集对应的列
    keep_idx <- match(pd$title, raw_titles)
    keep_idx <- keep_idx[!is.na(keep_idx)]
    cnt <- cnt[, keep_idx, drop = FALSE]
    colnames(cnt) <- pd$title
    if (ncol(cnt) != ncol(es)) {
      log_warn(gid, ": counts 样本数(", ncol(cnt), ") 与 pData(", ncol(pd), ") 不符，舍弃")
      meta_all[[gid]]$status <- "sample_count_mismatch"
      next
    }
    em_raw <- cnt
    # logexpr 也必须同步子集到保留的样本，否则 em 与 em_raw 列数不一致
    lex <- rc$logexpr[, pd$title, drop = FALSE]
    em <- collapse_dup(lex, rownames(lex))
    use_counts <- TRUE
    log_msg(gid, ": 使用 raw counts (", nrow(em_raw), " 基因 × ", ncol(em_raw), " 样本), voom 流程")
  } else {
    em <- collapse_dup(prep$expr, prep$sym)
    # 量纲检测：部分 GEO series matrix 是原始荧光强度（线性），必须先 log2
    em <- log_transform_if_needed(em, gid)
    # 样本间分布归一化（技术漂移）
    em <- normalize_within_dataset(em, gid)
  }

  # ---- DEG：counts 走 voom，microarray 走普通 limma ----
  if (use_counts) {
    # voom 需要 counts（未经 collapse）；对同 symbol 多 ENSG 求和
    cs <- data.table(sym = rownames(em_raw))
    cs <- cbind(cs, as.data.table(em_raw))
    agg <- cs[, lapply(.SD, sum), by = sym, .SDcols = setdiff(names(cs), "sym")]
    cm <- as.matrix(agg[, setdiff(names(agg), "sym"), with = FALSE])
    rownames(cm) <- agg$sym
    rr <- run_voom_deg(cm, grp, gid, lfc_th)
    tt <- rr$tt; deg <- rr$deg
  } else {
    design <- model.matrix(~ 0 + grp)
    colnames(design) <- levels(grp)
    fit <- lmFit(em, design)
    # 明确对比：case - control
    contr <- makeContrasts(case - control, levels = design)
    fit2 <- eBayes(contrasts.fit(fit, contr))
    # topTable 返回 data.frame；先取出 rownames 作 gene，再转 data.table（否则 .() 不可用）
    tt_df <- topTable(fit2, number = Inf, adjust.method = "BH")
    tt <- data.table(gene = rownames(tt_df), as.data.table(tt_df))
    tt[, dataset := gid]
    tt[, contrast := "case-control"]
    deg <- tt[adj.P.Val < deg_cfg$adj_p & abs(logFC) > lfc_th,
              .(gene, logFC, adj.P.Val, P.Value, dataset, contrast)]
  }
  fwrite(tt, file.path(out, paste0(gid, "_full_topTable.csv")))
  fwrite(deg, file.path(out, paste0(gid, "_DEG.csv")))
  log_msg(gid, ": DEG n=", nrow(deg), " (|lfc|>", lfc_th, ", adjP<", deg_cfg$adj_p, ")")
  results_deg[[gid]] <- deg

  # ---- 保存表达矩阵与分组（供 03/04 合并）----
  # 样本名加数据集前缀（与 merged_expr.csv 的列名保持一致，供 03/04 匹配）
  grp_rows[[gid]] <- data.table(dataset = gid,
                                 sample = paste0(gid, "_", colnames(em)),
                                 group = as.character(grp))
  expr_frames[[gid]] <- list(expr = em, dataset = gid)
}

meta_dt <- rbindlist(meta_all, fill = TRUE)
fwrite(meta_dt, file.path(out, "gse_verification_table.csv"))

# ------------------------------------------------------------
# 2. 合并表达矩阵（symbol 并集；某数据集缺失的基因用该数据集的均值填补）
#    用并集而非交集：不同平台覆盖的基因数差异大（4,000 vs 47,000），
#    取交集会被覆盖最少的数据集拖成 0，得不到任何可用矩阵。
# ------------------------------------------------------------
if (length(expr_frames) > 0) {
  all_syms <- Reduce(union, lapply(expr_frames, function(x) rownames(x$expr)))
  # 每个数据集至少要有一半基因出现在并集里，否则说明该数据集 symbol 质量有问题
  cover <- sapply(expr_frames, function(x) sum(rownames(x$expr) %in% all_syms) / nrow(x$expr))
  keep_ds <- names(cover)[cover >= 0.5]
  if (length(keep_ds) < length(cover)) {
    log_warn("以下数据集 symbol 覆盖率不足 50%，剔除: ",
             paste(setdiff(names(cover), keep_ds), collapse = ", "))
    expr_frames <- expr_frames[keep_ds]
    grp_rows <- grp_rows[keep_ds]
    all_syms <- Reduce(union, lapply(expr_frames, function(x) rownames(x$expr)))
  }
  log_msg("合并矩阵: ", length(expr_frames), " 数据集, symbol 并集 ", length(all_syms))
  if (length(all_syms) >= 100) {
    merged <- NULL; grp_all <- list()
    for (x in expr_frames) {
      # 按 all_syms 顺序重排；该数据集缺失的基因补 NA
      m <- matrix(NA_real_, nrow = length(all_syms), ncol = ncol(x$expr),
                  dimnames = list(all_syms, colnames(x$expr)))
      common <- intersect(all_syms, rownames(x$expr))
      m[common, ] <- x$expr[common, , drop = FALSE]
      colnames(m) <- paste0(x$dataset, "_", colnames(x$expr))
      merged <- if (is.null(merged)) m else cbind(merged, m)
      grp_all[[x$dataset]] <- grp_rows[[x$dataset]]
    }
    # 逐数据集填补 NA → 再逐样本 z-score
    for (x in expr_frames) {
      cols <- paste0(x$dataset, "_", colnames(x$expr))
      idx <- match(cols, colnames(merged))
      blk <- merged[, idx, drop = FALSE]
      na_mat <- is.na(blk)
      if (any(na_mat)) {
        # 该数据集未覆盖的基因 → 填该数据集的整体均值（z-score 后即为 0 = 均值水平）
        gm <- mean(blk, na.rm = TRUE)
        if (!is.finite(gm)) gm <- 0
        blk[na_mat] <- gm
      }
      # 逐样本 z-score（消除平台/量级差异）
      mu <- colMeans(blk, na.rm = TRUE)
      sdv <- apply(blk, 2, sd, na.rm = TRUE)
      sdv[!is.finite(sdv) | sdv == 0] <- 1
      merged[, idx] <- sweep(sweep(blk, 2, mu, "-"), 2, sdv, "/")
    }

    # ---- 批次校正（Combat）：保留分组，校正数据集效应 ----
    # 5 个数据集平台/组织/处理方式各异，合并后批次效应远大于生物学信号；
    # 不校正会让 WGCNA 模块与表型相关性趋近于 0（本项目实测 |r|≤0.15）。
    # 注意：Combat 必须在「每个基因都有值」的数据上跑，不能带 NA。
    if (isTRUE(CFG$transcriptomics$combat$run_if_multi_dataset) &&
        length(expr_frames) >= 2) {
      batch <- factor(rep(names(expr_frames), sapply(expr_frames, function(x) ncol(x$expr))))
      grp_dt <- rbindlist(grp_all)
      ord <- match(colnames(merged), grp_dt$sample)
      if (any(is.na(ord))) {
        log_warn("Combat：样本顺序无法与分组表对齐，跳过批次校正")
      } else {
        mm <- merged[, ord, drop = FALSE]
        gvec <- factor(grp_dt$group[ord])
        # ComBat 的 mod 必须与 batch 不共线。
        # 关键：要用带截距的 ~ group（截距列全为 1，ComBat 内部会自动剔除），
        #       不能用 ~ 0 + group —— 后者产生 control/case 两个哑变量，
        #       与 batch 哑变量组线性相关（batch 哑变量之和 = 全 1），
        #       design 矩阵秩亏 → "At least one covariate is confounded with batch"。
        # 前置条件：不能有某个批次全是同一组（否则分组与 batch 完全共线）。
        ds_grp <- table(batch, gvec)
        single_grp_ds <- rownames(ds_grp)[rowSums(ds_grp > 0) < 2]
        if (length(single_grp_ds)) {
          log_warn("Combat：以下数据集只有单一分组（", paste(single_grp_ds, collapse = ", "),
                   "），分组与批次共线 → 跳过 Combat")
        } else {
          design_mod <- model.matrix(~ gvec)
          cc <- tryCatch(
            sva::ComBat(dat = mm, batch = batch, mod = design_mod, par.prior = TRUE,
                        prior.plots = FALSE),
            error = function(e) { log_warn("Combat 失败: ", conditionMessage(e)); NULL })
          if (!is.null(cc)) {
            merged <- cc
            dimnames(merged) <- list(rownames(mm), colnames(mm))
            log_msg("Combat 批次校正完成（", length(levels(batch)), " 个批次, ",
                    "保留分组协变量）")
          }
        }
      }
    }
    merged_z <- merged
    fwrite(data.table(gene = rownames(merged_z),
                      as.data.table(merged_z)),
           file.path(out, "merged_expr.csv"))
    fwrite(rbindlist(grp_all), file.path(out, "sample_group.csv"))
    log_msg("合并矩阵已写出: ", nrow(merged), " 基因 × ", ncol(merged), " 样本")
  } else {
    log_warn("共同基因不足 100，未生成 merged_expr.csv")
  }
}

# ------------------------------------------------------------
# 3. 多数据集方向一致性 fallback
# ------------------------------------------------------------
all_deg <- rbindlist(results_deg, fill = TRUE)
if (length(results_deg) >= 2) {
  dir_tab <- unique(all_deg[, .(gene, direction = sign(logFC), dataset)])
  consistent <- dir_tab[, .(n_pos = sum(direction > 0), n_neg = sum(direction < 0),
                            n_ds = .N), by = gene]
  consistent[, consistent := (n_pos == n_ds | n_neg == n_ds) &
                              n_ds >= deg_cfg$fallback_consistent_datasets]
  fwrite(consistent, file.path(out, "direction_consistency.csv"))
  log_msg("方向一致基因（≥", deg_cfg$fallback_consistent_datasets, " 数据集）: ",
          sum(consistent$consistent, na.rm = TRUE))
}

# ------------------------------------------------------------
# 4. 候选基因列表
# ------------------------------------------------------------
final_genes <- if (nrow(all_deg)) unique(all_deg$gene) else character(0)
fwrite(data.table(gene = final_genes), file.path(out, "candidate_genes_deg.csv"))
log_msg("候选基因总数: ", length(final_genes))

update_state("02_transcriptomics", "DONE", paste(length(final_genes), "候选基因"))
log_msg("=== 02_geo_transcriptomics 完成 ===")
