# =============================
# Sankey / Alluvial (clean, ggpubr-free)
# Input: df2 (must exist in workspace)
# Output: ./out_sankey/
# Required packages: ggplot2, ggalluvial, dplyr, tidyr, stringr, scales, RColorBrewer
# =============================

# ---- 0. 清理可能的 ggpubr 污染（可选，但推荐） ----
if ("package:ggpubr" %in% search()) {
  try(detach("package:ggpubr", unload = TRUE, character.only = TRUE), silent = TRUE)
}

# ---- 1. 检查必要包 ----
required_pkgs <- c("ggplot2", "ggalluvial", "dplyr", "tidyr", "stringr", "scales", "RColorBrewer")
missing_pkgs <- required_pkgs[!(required_pkgs %in% installed.packages()[, "Package"])]
if (length(missing_pkgs) > 0) {
  stop("缺少包: ", paste(missing_pkgs, collapse = ", "),
       "\n请先在可用的 CRAN 镜像下安装（例如 options(repos='https://cloud.r-project.org')），然后重启 R 并重试。")
}
lapply(required_pkgs, require, character.only = TRUE)

# ---- 2. 输出目录 ----
out_dir <- "./out_sankey_3"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ---- 3. 基本校验：确认 df2 存在且含关键列 ----
if (!exists("df2")) stop("数据框 df2 不存在，请先加载/命名你的数据为 df2。")

need_cols <- c("LCA_class", "cod_display")
if (!any(c("status_any", "event") %in% colnames(df2))) {
  stop("df2 中既没有 status_any 也没有 event，脚本无法判定死亡。")
}
if (!all(need_cols %in% colnames(df2))) {
  stop("df2 缺少必须列: ", paste(setdiff(need_cols, colnames(df2)), collapse = ", "))
}

# ---- 4. 复制工作副本并做基本清洗 ----
df <- df2 %>%
  dplyr::mutate(
    LCA_class = as.character(LCA_class),
    cod_display = as.character(cod_display),
    cod_display = ifelse(is.na(cod_display), "", cod_display)
  )

# 判断死亡：优先用 status_any，其次用 event != 0
if ("status_any" %in% colnames(df)) {
  df <- df %>% mutate(is_death = ifelse(!is.na(status_any) & status_any == 1, TRUE, FALSE))
} else {
  df <- df %>% mutate(is_death = ifelse(!is.na(event) & event != 0, TRUE, FALSE))
}

cat("总样本数:", nrow(df), "，死亡数:", sum(df$is_death), "\n")
if (sum(df$is_death) == 0) stop("没有检测到死亡样本，请检查 status_any 或 event 列。")

# ---- 5. 仅保留死亡样本（如需包含存活者，把 filter 去掉） ----
df_dead <- df %>% filter(is_death)

# ---- 6. 构造中间节点：UC (uterine cancer) vs nonUC ----
# 根据 cod_display 中关键词判定 UC（可按需扩展关键词）
uc_pattern <- "(uterus|corpus|endometrium|uterine|corpus uteri)"
df_dead <- df_dead %>%
  mutate(cause_main = ifelse(stringr::str_detect(tolower(cod_display), uc_pattern), "UC", "nonUC"))

# ---- 7. 构造右侧详细死因（按关键词分类，可根据实际 cod_display 调整） ----
df_dead <- df_dead %>%
  mutate(
    cause_detail = case_when(
      cause_main == "UC" ~ "Uterine Cancer",  # 本癌
      str_detect(tolower(cod_display), "heart|cardio|ischemic|hypertens|coronary") ~ "Cardiovascular",
      str_detect(tolower(cod_display), "pneumonia|influenza|respir|pulmonary|lung") ~ "Respiratory",
      str_detect(tolower(cod_display), "septic|infection|covid|infect") ~ "Infectious",
      str_detect(tolower(cod_display), "diabetes") ~ "Diabetes.Mellitus",
      str_detect(tolower(cod_display), "alzheim|alzheimer") ~ "Alzheimers",
      str_detect(tolower(cod_display), "liver|hepatic|cirrhosis") ~ "GI.and.liver",
      str_detect(tolower(cod_display), "kidney|renal|neph") ~ "Renal",
      str_detect(tolower(cod_display), "external|accident|injury|suicide|homicide") ~ "External.causes",
      str_detect(tolower(cod_display), "other cancer|malignant|metasta|secondary|metastasis") ~ "Other.cancers",
      TRUE ~ "Other.causes"
    )
  )

# ---- 8. 合并样本量极小的右侧类别（阈值可调，默认 0.5%） ----
min_prop <- 0.005
tbl_cd <- df_dead %>% count(cause_detail) %>% mutate(prop = n / sum(n))
small_cd <- tbl_cd %>% filter(prop < min_prop) %>% pull(cause_detail)
if (length(small_cd) > 0) {
  df_dead <- df_dead %>% mutate(cause_detail2 = ifelse(cause_detail %in% small_cd, "Other.small", cause_detail))
} else {
  df_dead <- df_dead %>% mutate(cause_detail2 = cause_detail)
}

cat("右侧最终类别频次：\n")
print(sort(table(df_dead$cause_detail2), decreasing = TRUE))

# ---- 9. 汇总为流量表：LCA_class -> cause_main -> cause_detail2 ----
sankey_df <- df_dead %>%
  group_by(LCA_class, cause_main, cause_detail2) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(LCA_class, cause_main, desc(n))

# 保存表格备查
write.csv(sankey_df, file.path(out_dir, "sankey_flow_table.csv"), row.names = FALSE)
cat("已保存 sankey_flow_table.csv 到", out_dir, "\n")

# ---- 10. 为 ggalluvial 准备因子顺序并绘图（3 列：LCA, UC/nonUC, cause_detail2） ----
# 指定左-中-右顺序（左侧顺序按现有 LCA_class 顺序）
left_levels <- unique(sankey_df$LCA_class)
mid_levels <- c("UC", "nonUC")
right_levels <- names(sort(table(df_dead$cause_detail2), decreasing = TRUE))

sankey_df <- sankey_df %>%
  mutate(
    LCA_class = factor(LCA_class, levels = left_levels),
    cause_main = factor(cause_main, levels = mid_levels),
    cause_detail2 = factor(cause_detail2, levels = right_levels)
  )

# 绘图（三列 alluvial）
p_alluvial <- ggplot(sankey_df,
                     aes(axis1 = LCA_class, axis2 = cause_main, axis3 = cause_detail2,
                         y = n, fill = LCA_class)) +
  geom_alluvium(aes(fill = LCA_class), width = 0.25, knot.pos = 0.5, alpha = 0.85, colour = NA) +
  geom_stratum(width = 0.25, fill = "grey92", color = "grey30") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
  scale_x_discrete(limits = c("LCA", "UC_vs_nonUC", "CauseDetail"), expand = c(.12, .05)) +
  scale_y_continuous(labels = scales::comma_format()) +
  scale_fill_brewer(palette = "Set2") +
  labs(x = NULL, y = "Number of deaths", fill = "LCA class",
       title = "Flow: LCA_class → UC/nonUC → specific cause of death") +
  theme_minimal(base_size = 13) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.position = "right"
  )
p_alluvial
# ---- 11. 保存 PNG（高分辨率，投稿级） ----
png_file <- file.path(out_dir, "sankey_alluvial_UC_nonUC.png")
ggsave(png_file, plot = p_alluvial, width = 14, height = 6, dpi = 300)
cat("已保存图片：", png_file, "\n")

# ---- 12. （可选）生成仅两列的流（LCA -> cause_detail2），用于简化版图 ----
sankey_df2 <- sankey_df %>%
  group_by(LCA_class, cause_detail2) %>%
  summarise(n = sum(n), .groups = "drop")

p_alluvial2 <- ggplot(sankey_df2, aes(axis1 = LCA_class, axis2 = cause_detail2, y = n, fill = LCA_class)) +
  geom_alluvium(aes(fill = LCA_class), width = 0.25, knot.pos = 0.5, alpha = 0.85) +
  geom_stratum(width = 0.25, fill = "grey92", color = "grey30") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
  scale_x_discrete(limits = c("LCA", "CauseDetail"), expand = c(.12, .05)) +
  scale_y_continuous(labels = scales::comma_format()) +
  scale_fill_brewer(palette = "Set2") +
  labs(x = NULL, y = "Number of deaths", fill = "LCA class",
       title = "Flow: LCA_class → cause detail") +
  theme_minimal(base_size = 13) +
  theme(panel.grid = element_blank(), axis.text.y = element_blank(), legend.position = "right")

png_file2 <- file.path(out_dir, "sankey_alluvial_UC_nonUC_simple.png")
ggsave(png_file2, plot = p_alluvial2, width = 12, height = 6, dpi = 300)
cat("已保存简化图：", png_file2, "\n")

# ---- 13. 保存 summary table（按 LCA 汇总 UC vs nonUC 比例）----
summary_table <- df_dead %>%
  group_by(LCA_class, cause_main) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(LCA_class) %>%
  mutate(prop = n / sum(n)) %>%
  arrange(LCA_class, desc(n))

write.csv(summary_table, file.path(out_dir, "summary_table_LCA_UC_nonUC.csv"), row.names = FALSE)
cat("已保存 summary_table_LCA_UC_nonUC.csv\n")

# ---- 完成提示 ----
cat("全部完成。输出文件夹：", normalizePath(out_dir), "\n")
