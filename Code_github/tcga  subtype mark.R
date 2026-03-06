vars_lca <- c("age_cat","race","stage","grade","histol")

# 保存训练集的levels
train_levels <- lapply(df_lca[, vars_lca], levels)

df_merged_recoded <- df_merged

for(v in vars_lca){
  df_merged_recoded[[v]] <- factor(
    df_merged_recoded[[v]],
    levels = train_levels[[v]]   # 强制继承训练levels
  )
}

colSums(is.na(df_merged_recoded[, vars_lca]))
df_merged_num <- df_merged_recoded

for(v in vars_lca){
  df_merged_num[[v]] <- as.integer(df_merged_recoded[[v]])
}

for(v in vars_lca){
  cat("\n", v, "\n")
  print(table(df_merged_num[[v]], useNA="ifany"))
}

result_post <- poLCA.posterior(
  lca_model <- lca_fits[[4]],
  df_merged_num[, vars_lca]
)

posterior_df <- as.data.frame(result_post)
colnames(posterior_df) <- paste0("posterior_Class", 1:ncol(posterior_df))

df_final <- cbind(df_merged, posterior_df)

df_final$predicted_class <- apply(
  posterior_df,
  1,
  which.max
)

df_final$max_posterior <- apply(
  posterior_df,
  1,
  max
)

table(df_final$predicted_class)

summary(df_final$max_posterior)

df_high_conf <- df_final[df_final$max_posterior >= 0.6, ]
