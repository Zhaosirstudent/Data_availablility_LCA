# 你要用的原数据框（你已给出的示例是 df2）
# 指示变量列表（manifest variables）
indicators <- c("age_cat", "race", "stage", "grade", "histol")
# 2. (进阶) 如果只想替换特定列 (例如 LCA 相关的列)
lca_vars <- c("age_cat", "race", "stage", "grade", "histol")
df2 <- df2 %>%
  mutate(across(all_of(lca_vars), ~ na_if(., "unknown")))
# 1) 检查这些变量是否存在并报告每列的 NA 数
missing_check <- sapply(df2[indicators], function(x) sum(is.na(x)))
cat("每个指示变量的 NA 数：\n")
print(missing_check)

# 2) 按你的要求 -- 删除在任一指示变量上为 NA 的行
n_before <- nrow(df2)
df2_clean <- df2 %>%
  filter(!if_any(all_of(indicators), is.na))

n_after <- nrow(df2_clean)
cat("删除前行数:", n_before, "\n")
cat("删除后行数:", n_after, "\n")
cat("共删除行数:", n_before - n_after, "\n")

# 3) 快速复核：删除后这些变量是否还有 NA
post_missing_check <- sapply(df2_clean[indicators], function(x) sum(is.na(x)))
cat("删除后每个指示变量的 NA 数（应全部为0）：\n")
print(post_missing_check)

# 4) 将用于建模的指示变量编码为 poLCA 需要的 1,2,... 整数
#    为保留原始标签，先复制一份用于建模
lca_for_model <- df2_clean %>%
  select(all_of(indicators)) %>%
  mutate(across(everything(), ~ as.integer(as.factor(.))))

# 如果需要查看各列的 levels（确认编码）
# lapply(df2_clean[indicators], function(x) levels(as.factor(x)))

# 5) 构建 poLCA 公式并运行 1 到 6 类的比较
f <- as.formula(paste0("cbind(", paste(indicators, collapse = ","), ") ~ 1"))

set.seed(12345)
minK <- 1
maxK <- 6
models <- vector("list", length = maxK)
names(models) <- as.character(minK:maxK)
aic_vals <- bic_vals <- numeric(maxK)

for (k in minK:maxK) {
  cat("Fitting poLCA with nclass =", k, "...\n")
  m <- poLCA(f, data = lca_for_model, nclass = k,
             maxiter = 2000, nrep = 10, verbose = FALSE)
  models[[as.character(k)]] <- m
  aic_vals[k] <- m$aic
  bic_vals[k] <- m$bic
}

compare_tbl <- data.frame(
  K = minK:maxK,
  AIC = aic_vals[minK:maxK],
  BIC = bic_vals[minK:maxK]
)
print(compare_tbl)

best_k <- compare_tbl$K[which.min(compare_tbl$BIC)]
cat("根据 BIC，最佳类数 (best_k) =", best_k, "\n")

best_model <- models[[as.character(best_k)]]

# 6) 将后验类别（predclass）写回到 df2_clean（注意 predclass 与 lca_for_model 行顺序一致）
df2_clean$LCA_class <- best_model$predclass

# 7) 输出部分结果检查
cat("各类先验概率 (class probs):\n")
print(best_model$P)
cat("\n示例：清洗后数据的前 6 行（含 LCA_class）：\n")
print(head(df2_clean[, c(indicators, "LCA_class")]))

# 8) 如需保存
# write.csv(df2_clean, "df2_clean_with_LCA_class.csv", row.names = FALSE)