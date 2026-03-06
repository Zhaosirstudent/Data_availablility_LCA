# -----------------------
# SEER: Cancer-specific survival (KM) + Competing risks (CIF)
# 输入数据框：df2 （含 time_months, event (0/1/2), 以及分组列）
# 说明：脚本假设 event: 1 = cancer-specific death, 2 = other cause death, 0 = censored/alive
# -----------------------
out_dir <- "./LCA_DSS_curve_02"
# 0. 包检查与载入
req <- c("dplyr","survival","survminer","cmprsk","ggplot2","tidyr","readr","forcats")
miss <- req[!(req %in% installed.packages()[,"Package"])]
if(length(miss)>0) {
  stop("缺少 R 包：", paste(miss,collapse=", "),
       "\n请先运行：options(repos='https://cloud.r-project.org'); install.packages(c(", 
       paste(sprintf("'%s'", miss), collapse=","), "))")
}
library(dplyr); library(survival); library(survminer); library(cmprsk)
library(ggplot2); library(tidyr); library(readr); library(forcats)

# 1. 基本设置（根据需要改）
df <- df2   # 你的 SEER 数据框（如果名字不同请改）
time_col <- "time_months"    # 时间（单位：月）
event_col <- "event"         # 事件编码（0/1/2）
group_var  <- "LCA_class"    # 分组变量（例如 LCA_class, treatment_type, stage ...）
out_dir <- "./out_SEER_css"
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 2. 检查并确认 event 编码
table_event <- table(df[[event_col]], useNA = "always")
print(table_event)
message("脚本默认：1=cancer death, 2=other death, 0=censored. 若你的编码不同，请先重编码再运行。")

# 若你的编码不同，可以在此修改映射，例如：
# df[[event_col]] <- dplyr::case_when(df$orig_cause=="Cancer" ~ 1, df$orig_cause=="Other" ~ 2, TRUE ~ 0)

# 3. 保留必要列并去 NA
df_plot <- df %>%
  dplyr::select(all_of(c(time_col, event_col, group_var))) %>%
  dplyr::rename(time = !!time_col, fstatus = !!event_col, group = !!group_var) %>%
  dplyr::filter(!is.na(time) & !is.na(fstatus) & !is.na(group)) %>%
  mutate(group = as.factor(group))

# 可选：把时间从月转换为年（若想以年为 X 轴）
df_plot <- df_plot %>% mutate(time_years = time / 12)

# 4A. Cause-specific survival (KM) —— 其它死因当删失
#    Surv(time, event) 的 event 为 (fstatus==1)
df_plot <- df_plot %>% mutate(cs_event = ifelse(fstatus == 2, 1L, 0L))#可改1,2

# 拟合 Kaplan-Meier（按组）
surv_fit_cs <- survfit(Surv(time_years, cs_event) ~ group, data = df_plot)

# 绘图（使用 survminer，含置信区间可选）
p_km <- ggsurvplot(
  surv_fit_cs,
  data = df_plot,
  risk.table = TRUE,
  pval = TRUE,
  conf.int = FALSE,
  xlab = "Time (years)",
  ylab = "Non-EC survival",
  legend.title = group_var,
  palette = "Dark2",
  ggtheme = theme_classic(base_size = 18)   # 关键：classic 显示实线轴
)

# 主图 theme 调整
p_km$plot <- p_km$plot +
  theme(
    # 去除网格
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    
    # 坐标轴线
    axis.line = element_line(color = "black", size = 1.2),
    
    # 坐标轴刻度
    axis.ticks = element_line(size = 1),
    axis.ticks.length = unit(0.25, "cm"),
    
    # 字体
    axis.title = element_text(size = 20, face = "bold"),
    axis.text = element_text(size = 18),
    
    # 图例
    legend.title = element_text(size = 18, face = "bold"),
    legend.text = element_text(size = 12),
    legend.position = "top"
  )

# risk table 同步风格
p_km$table <- p_km$table +
  theme_classic(base_size = 16) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text.y = element_text(size = 14),
    axis.text.x = element_text(size = 14),
    axis.line = element_line(color = "black", size = 1)
  )

p_km

# 保存 KM 图（图 + risk table 作为单个对象）
png_km <- file.path(out_dir, paste0("KM_Non-UC_survival_by_", group_var, ".png"))#kegai
ggsave(filename = png_km, plot = print(p_km), width = 10, height = 7, dpi = 300)
message("Saved KM plot: ", png_km)

# 导出 log-rank p 值（survdiff）
survdiff_res <- survdiff(Surv(time_years, cs_event) ~ group, data = df_plot)
p_lr <- 1 - pchisq(survdiff_res$chisq, length(survdiff_res$n)-1)
lr_df <- tibble::tibble(test = "log-rank", chisq = survdiff_res$chisq, p.value = p_lr)
readr::write_csv(lr_df, file.path(out_dir, paste0("KM_logrank_by_", group_var, ".csv")))
message("Saved log-rank result.")

# 4B. Competing Risks: CIF（推荐） —— 使用 cmprsk::cuminc
# ftime = time (months or years — 保持一致，这里用 years)
# fstatus: 0=censor, 1=cancer death, 2=other death
# group: 分组因子

# 注意：cmprsk::cuminc 要求 fstatus 为整数向量（0,1,2,...）
ci <- cmprsk::cuminc(ftime = df_plot$time_years, fstatus = df_plot$fstatus, group = df_plot$group)

# 查看对象
print(ci)

# Gray 检验（组间比较）—— cmprsk::cuminc 的输出包含 Tests（或可由 print 获得 p-value）
# 为 cancer-specific death (cause = 1) 提取 Gray p（若存在）
# cuminc 以 "group=level" 形式存储曲线，Tests 行对应比较
# 简单提取示例（若有多个组，Tests 中会含 p 值）
if(!is.null(ci$Tests)) {
  tests_df <- as.data.frame(ci$Tests)
  readr::write_csv(tests_df, file.path(out_dir, paste0("cuminc_gray_tests_by_",group_var,".csv")))
  message("Saved Gray test results.")
} else {
  message("cuminc object has no $Tests component (可能组只有1类)。")
}

# 5. 将 cuminc 的数据整理成 tidy 表，画出 CIF（仅绘制 cause==1，即癌症特异性死亡）
# cuminc 的名字形式如 "group=G1 1" 或 "1", we will parse them.

# 把 cuminc 转为数据框（适配不同 R 版本输出）
ci_list <- ci
# 获取名称
nm <- names(ci_list)
# 我们只保留与 cause==1 有关的元素（末尾或第二部分为 "1"）
ci_items <- nm[grepl("\\b1$", nm)]  # name ending with ' 1' or '1'
ci_items

# 构建 tidy dataframe
ci_df <- purrr::map_dfr(ci_items, function(it) {
  x <- ci_list[[it]]
  # x$time, x$est are typical
  tibble::tibble(
    name = it,
    time = x$time,
    est = x$est
  )
}) %>%
  mutate(
    # name 格式可能 "group=G1 1" 或 "G1 1" ，提取 group level
    group = stringr::str_extract(name, "(?<=group=)[^ ]+|^[^ ]+(?=\\s1$)|(?<=\\=)[^ ]+"),
    # 也处理只有单组名为 "1" 的情况 -> NA
    group = ifelse(is.na(group), "all", group)
  )

# 更稳健的解析：尝试多种 pattern
ci_df <- ci_df %>%
  mutate(group = case_when(
    str_detect(name, "group=") ~ str_replace(str_extract(name, "group=[^ ]+"), "group=", ""),
    str_detect(name, " ") ~ word(name, 1),
    TRUE ~ "all"
  ))

# CIF 绘图（cause-specific）
p_cif <- ggplot(ci_df, aes(x = time, y = est, color = group)) +
  geom_line(size = 1.2) +
  labs(
    x = "Time (years)",
    y = "CIF of CSM",
    color = group_var,
    title = paste0(" ", group_var)
  ) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme_classic(base_size = 18) +   # 关键：classic 显示实线轴
  theme(
    # 去除网格
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    
    # 坐标轴线
    axis.line = element_line(color = "black", size = 1.2),
    
    # 坐标轴刻度
    axis.ticks = element_line(size = 1),
    axis.ticks.length = unit(0.25, "cm"),
    
    # 字体
    axis.title = element_text(size = 20, face = "bold"),
    axis.text = element_text(size = 18),
    
    # 图例
    legend.title = element_text(size = 18, face = "bold"),
    legend.text = element_text(size = 16),
    legend.position = "top",
    
    # 标题
    plot.title = element_text(size = 20, face = "bold", hjust = 0)
  )

png_cif <- file.path(out_dir, paste0("CIF_cancer_specific_by_", group_var, ".png"))
ggsave(filename = png_cif, plot = p_cif, width = 9, height = 6, dpi = 300)
message("Saved CIF plot: ", png_cif)

# 6. 若要同时绘制 CIF（所有 cause）并区分 cause，可以如下：
# 将 cuminc 所有元素提取并 tidy（包含 cause 号）
ci_all_items <- nm   # 所有名字
ci_all_df <- purrr::map_dfr(ci_all_items, function(it) {
  x <- ci_list[[it]]
  tibble::tibble(
    name = it,
    time = x$time,
    est = x$est
  )
}) %>%
  mutate(
    # 解析组与 cause：通常 name 形如 "group=G1 1" 或 "1"
    cause = str_extract(name, "[0-9]+$"),
    group = case_when(
      str_detect(name, "group=") ~ str_replace(str_extract(name, "group=[^ ]+"), "group=", ""),
      str_detect(name, " ") ~ word(name,1),
      TRUE ~ "all"
    ),
    cause = as.integer(cause)
  )

# 绘制 cause 区分的 CIF（示例，仅当 cause 数不多时有意义）
p_cif_all <- ggplot(ci_all_df, aes(x = time, y = est, color = group, linetype = factor(cause))) +
  geom_line(size = 1) +
  labs(x = "Time (years)", y = "Cumulative incidence", color = group_var, linetype = "Cause",
       title = paste0("CIF by ", group_var, " (cause differentiated)")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme_minimal(base_size = 13)

png_cif_all <- file.path(out_dir, paste0("CIF_all_causes_by_", group_var, ".png"))
ggsave(filename = png_cif_all, plot = p_cif_all, width = 10, height = 6, dpi = 300)
message("Saved CIF (all causes) plot: ", png_cif_all)

# 7. 导出用于绘图的 tidy 表供进一步标注与作图用
readr::write_csv(ci_df, file.path(out_dir, paste0("cif_cause1_tidy_by_",group_var,".csv")))
readr::write_csv(ci_all_df, file.path(out_dir, paste0("cif_allcauses_tidy_by_",group_var,".csv")))
message("CIF 数据已导出为 CSV 到：", out_dir)

# 8. 额外提示：若你想在图上标注 Gray p 值（组间比较），可把上面 cuminc 的 Tests 中的 p 值读出并加注。
#    例如（当 Tests 可用时）：
if(!is.null(ci$Tests)) {
  # 取出针对 cause 1 的 tests：名称中含 "1" 且含 "Tests" 对应的行
  tests_table <- as.data.frame(ci$Tests)
  # 写入文件
  readr::write_csv(tests_table, file.path(out_dir, paste0("cuminc_Gray_tests_raw_by_",group_var,".csv")))
  message("Gray test raw table saved.")
}

# 完成
message("全部完成。输出目录：", normalizePath(out_dir))
