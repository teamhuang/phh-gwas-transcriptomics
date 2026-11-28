#!/usr/bin/env Rscript
# ============================================================
# 04_ml_features.R
# LASSO(10折) / RF / SVM-RFE → ≥2 算法交集 → 3–6 基因
# AUC（单基因 >0.7 / 联合 >0.8）+ bootstrap 95% CI
# 小样本定位：优先排序工具（不做诊断主张）
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

suppressPackageStartupMessages({
  library(glmnet); library(randomForest); library(e1071); library(pROC); library(data.table)
})
set_seed()

m_dir <- ensure_dir(ROOT, CFG$paths$ml)
update_state("04_ml", "START")
m_cfg <- CFG$ml

expr_file <- file.path(ROOT, CFG$paths$transcriptomics, "merged_expr.csv")
grp_file  <- file.path(ROOT, CFG$paths$transcriptomics, "sample_group.csv")
if (!file.exists(expr_file) || !file.exists(grp_file)) {
  log_warn("缺少 merged_expr.csv / sample_group.csv → 跳过 ML（需 02 补充输出）")
  update_state("04_ml", "SKIPPED", "缺输入")
  quit(save = "no", status = 0)
}

X <- fread(expr_file); symbols <- X[[1]]; X <- as.matrix(X[, -1, with = FALSE])
rownames(X) <- symbols
ph <- fread(grp_file)
y <- factor(ph$group)[match(colnames(X), ph$sample)]
keep <- !is.na(y); X <- X[, keep, drop = FALSE]; y <- y[keep]
log_msg("ML 输入: ", nrow(X), " 基因 × ", ncol(X), " 样本; 组分布: ", paste(table(y), collapse = "/"))

# 候选特征：DEG ∪ hub ∪ WGCNA hub
cand <- unique(c(
  fread(file.path(ROOT, CFG$paths$transcriptomics, "candidate_genes_deg.csv"))$gene,
  if (file.exists(file.path(ROOT, CFG$paths$wgcna, "module_hub_genes.csv")))
    fread(file.path(ROOT, CFG$paths$wgcna, "module_hub_genes.csv"))$gene
))
cand <- intersect(cand, rownames(X))
if (length(cand) < 5) { log_warn("候选特征不足 5，跳过 ML"); quit(save = "no") }
Xc <- t(X[cand, , drop = FALSE])  # 样本 × 基因
log_msg("候选特征: ", length(cand))

# ---- 1. LASSO（10 折 CV）----
cv <- cv.glmnet(Xc, y, family = "binomial", alpha = 1, nfolds = m_cfg$lasso_folds, type.measure = "auc")
lasso_genes <- coef(cv, s = "lambda.min") |> { \(b) data.table(gene = rownames(b), b = as.numeric(b)) }() |>
  { \(d) d[b != 0 & gene != "(Intercept)"]$gene }()
log_msg("LASSO: ", paste(lasso_genes, collapse = ", "), " (AUC=", round(cv$cvm[cv$lambda == cv$lambda.min], 3), ")")

# ---- 2. 随机森林（重要性 top）----
rf <- randomForest(x = Xc, y = y, ntree = m_cfg$rf_ntree, importance = TRUE)
imp <- importance(rf, type = 1)[, 1]
rf_genes <- names(sort(imp, decreasing = TRUE))[1:min(6, length(cand))]
log_msg("RF top: ", paste(rf_genes, collapse = ", "))

# ---- 3. SVM-RFE（线性 SVM 权重排序，逐步剔除最弱特征）----
svm_rfe <- function(X, y) {
  feats <- colnames(X); ranked <- c()
  while (length(feats) > 1) {
    m <- svm(x = X[, feats, drop = FALSE], y = y, kernel = "linear", cost = 1)
    # 支持向量上的权重模长（平方和 = 特征对超平面的贡献强度）
    sv <- X[m$index, feats, drop = FALSE]
    w <- colSums(sv * as.numeric(m$coefs))
    worst <- names(sort(abs(w)))[1]
    ranked <- c(ranked, worst); feats <- setdiff(feats, worst)
  }
  c(ranked, feats)  # 从差到好
}
rk <- svm_rfe(Xc, y)
svm_genes <- rev(rk)[1:min(6, length(rk))]
log_msg("SVM-RFE top: ", paste(svm_genes, collapse = ", "))

# ---- 交集 ----
votes <- table(c(lasso_genes, rf_genes, svm_genes))
sel_genes <- names(votes)[votes >= m_cfg$min_algorithm_overlap]
sel_genes <- sel_genes[seq_len(min(length(sel_genes), m_cfg$final_gene_count[2]))]
log_msg("算法交集（≥", m_cfg$min_algorithm_overlap, "）: ", paste(sel_genes, collapse = ", "))
fwrite(data.table(algorithm = c("lasso", "rf", "svm_rfe"),
                  genes = c(paste(lasso_genes, collapse = ";"),
                            paste(rf_genes, collapse = ";"),
                            paste(svm_genes, collapse = ";"))),
       file.path(m_dir, "algorithm_results.csv"))

# ---- AUC + bootstrap CI ----
calc_auc_ci <- function(scores, y, n_boot = m_cfg$bootstrap_n) {
  r <- roc(y, as.numeric(scores), quiet = TRUE)
  set.seed(CFG$global$seed)
  aucs <- replicate(n_boot, {
    idx <- sample(seq_along(y), replace = TRUE)
    tryCatch(as.numeric(roc(y[idx], scores[idx], quiet = TRUE)$auc), error = function(e) NA)
  })
  ci <- quantile(aucs, c(0.025, 0.975), na.rm = TRUE)
  list(auc = as.numeric(r$auc), lo = ci[1], hi = ci[2])
}

res <- rbindlist(lapply(sel_genes, function(g) {
  a <- calc_auc_ci(Xc[, g], y)
  data.table(gene = g, auc = a$auc, lo = a$lo, hi = a$hi,
             pass_single = a$auc > m_cfg$auc_single, pass_combined = NA)
}))
if (length(sel_genes) >= 2) {
  fit <- glm(y ~ ., data = data.frame(y = y, Xc[, sel_genes, drop = FALSE]), family = binomial)
  comb <- predict(fit, type = "response")
  a <- calc_auc_ci(comb, y)
  res <- rbind(res, data.table(gene = "combined", auc = a$auc, lo = a$lo, hi = a$hi,
                               pass_single = NA, pass_combined = a$auc > m_cfg$auc_combined))
}
fwrite(res, file.path(m_dir, "auc_results.csv"))
# 05/06 会读 selected_genes.csv 作为候选输入之一
fwrite(data.table(gene = sel_genes), file.path(m_dir, "selected_genes.csv"))
log_msg("AUC 汇总:\n", paste(capture.output(print(res)), collapse = "\n"))
log_warn("注：本模块在小样本下仅作为特征优先排序工具，不主张诊断价值（方案预设）")

update_state("04_ml", "DONE", paste(length(sel_genes), "特征基因"))
log_msg("=== 04_ml_features 完成 ===")
