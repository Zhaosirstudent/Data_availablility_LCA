# ---------------------------
# 1. 参数（按需修改）
vars_lca <- c("age_cat","race","stage","grade","histol")
out_csv <- "df_merged_lca_assigned_aligned.csv"
threshold <- 0.7
# ---------------------------

# 2. 基本检查
if (!exists("df_lca") || !exists("df_merged")) stop("请先确保 df_lca 与 df_merged 已加载到环境。")
if (!exists("lca_model")) stop("请先加载 lca_model（poLCA 拟合对象）。")

# 3. 保存训练时的 levels（来自 df_lca），并打印以供确认
levels_list <- lapply(df_lca[vars_lca], function(x) levels(as.factor(x)))
cat("=== Training (df_lca) levels for LCA vars ===\n")
print(levels_list)

# 4. 对 df_merged 强制对齐 levels（会把不在 training levels 的值变为 NA）
df_merged_aligned <- df_merged  # 复制一份以免覆盖

mismatch_report <- list()

for (v in vars_lca) {
  train_lv <- levels_list[[v]]
  # 强制因子levels为训练时顺序（保持顺序非常关键）
  df_merged_aligned[[v]] <- factor(df_merged_aligned[[v]], levels = train_lv)
  # 统计 newdata 中未匹配到的值
  bad_vals <- unique(df_merged[[v]][! df_merged[[v]] %in% train_lv])
  if (length(bad_vals) > 0) {
    mismatch_report[[v]] <- bad_vals
    warning(sprintf("变量 %s 存在训练中未见的值（这些值将变为 NA）： %s",
                    v, paste(bad_vals, collapse = ", ")))
  }
  # 报告 NA 个数（包括原有 NA 与因未匹配产生的 NA）
  na_count <- sum(is.na(df_merged_aligned[[v]]))
  cat(sprintf("Var %s: after align -> NA_count = %d\n", v, na_count))
  # 为可视化/检查输出 mapping（level -> code）
  cat("Mapping (level -> code):\n")
  print(data.frame(level = train_lv, code = seq_along(train_lv), stringsAsFactors = FALSE))
  cat("\n-----------------\n")
}

if (length(mismatch_report) > 0) {
  cat("注意：发现以下变量存在训练中未见的新水平（请手工检查并映射）:\n")
  print(mismatch_report)
} else {
  cat("所有变量与训练时 levels 对齐（未发现训练中未见的新水平）。\n")
}

# 5. 将对齐后的因子转为整数编码（与训练时 as.integer(as.factor(.)) 一致）
df_merged_num <- df_merged_aligned
for (v in vars_lca) {
  # 因为我们已经把因子 levels 指定为训练 levels，as.integer 产生的编码与训练一致
  df_merged_num[[v]] <- as.integer(df_merged_aligned[[v]])
}

# 6. 检查转换结果（显示每个变量编码的分布）
cat("\n=== Encoded value distribution in df_merged_num ===\n")
for (v in vars_lca) {
  cat("\nVariable:", v, "\n")
  print(table(df_merged_num[[v]], useNA = "ifany"))
  cat("\n")
}

# 7. 预测函数（使用先前给你的数值稳定版本）
predict_lca_posteriors <- function(lca_model, newdata, vars,
                                   threshold = 0.7,
                                   eps = 1e-12) {
  if (is.null(lca_model$probs) || is.null(lca_model$P)) {
    stop("lca_model 需要包含 $probs 与 $P（poLCA 模型对象）。")
  }
  if (!all(vars %in% names(newdata))) {
    stop("newdata 中缺少 vars 指定的列: ",
         paste(setdiff(vars, names(newdata)), collapse = ", "))
  }
  
  probs_list <- lca_model$probs
  priors <- as.numeric(lca_model$P)
  K <- length(priors)
  n <- nrow(newdata)
  
  # 把每个编码转为字符（函数内部会与 prob_mat 的 rownames 比对）
  for (v in vars) newdata[[v]] <- as.character(newdata[[v]])
  
  # 初始 log prior
  loglik <- matrix(log(priors + eps), nrow = n, ncol = K, byrow = TRUE)
  
  for (v in vars) {
    prob_mat <- probs_list[[v]]
    if (is.null(dim(prob_mat))) prob_mat <- matrix(prob_mat, nrow = 1)
    
    # 逐行处理该变量的条件概率
    # 构造 n x K 矩阵
    p_rows <- matrix(eps, nrow = n, ncol = K)
    rownames_prob <- rownames(prob_mat)
    
    for (i in seq_len(n)) {
      val <- newdata[[v]][i]
      if (is.na(val) || val == "") next
      if (val %in% rownames_prob) {
        p_rows[i, ] <- as.numeric(prob_mat[val, , drop = TRUE])
        p_rows[i, p_rows[i, ] == 0] <- eps
      } else {
        # 保持 eps（代表训练中未见该等级）
        p_rows[i, ] <- rep(eps, K)
      }
    }
    loglik <- loglik + log(p_rows)
  }
  
  # softmax 转回概率
  post <- matrix(NA_real_, nrow = n, ncol = K)
  for (i in seq_len(n)) {
    v <- loglik[i, ]
    mv <- max(v)
    rv <- exp(v - mv)
    post[i, ] <- rv / sum(rv)
  }
  colnames(post) <- paste0("posterior_Class", seq_len(K))
  
  predicted_index <- apply(post, 1, which.max)
  max_post <- apply(post, 1, max)
  predicted_label <- paste0("Class", predicted_index)
  probable_flag <- max_post >= threshold
  
  out <- cbind(newdata,
               as.data.frame(post, stringsAsFactors = FALSE),
               data.frame(predicted_class = predicted_label,
                          predicted_index = predicted_index,
                          max_posterior = max_post,
                          predicted_confident = probable_flag,
                          stringsAsFactors = FALSE))
  return(out)
}

# 8. 用 df_merged_num 运行 posterior 计算（注意我们传入的是整数编码的数据框）
result_df <- predict_lca_posteriors(lca_model <- lca_fits[[4]]
,
                                    newdata = df_merged_num,
                                    vars = vars_lca,
                                    threshold = threshold)

# 9. 简要汇总 & 导出
cat("\nPredicted class counts:\n")
print(table(result_df$predicted_class, useNA = "ifany"))

cat("\nSummary of posterior max:\n")
print(summary(result_df$max_posterior))

# 导出包含 posterior 与预测标签的表
write.csv(result_df, out_csv, row.names = FALSE)
cat("\n已导出：", out_csv, "\n")
