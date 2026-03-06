# 完整代码：生成 a,b,d,e 四幅图并合并保存
# 依赖包：ggplot2, dplyr, tidyr, scales, patchwork
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(ggplot2, dplyr, tidyr, scales, patchwork)

# 假设 df_high_conf 已在当前环境中
# 数据预处理
df <- df_high_conf
library(dplyr)
library(ggplot2)
library(scales)

df <- df_high_conf %>%
  mutate(
    predicted_class = as.integer(predicted_class),
    LCA = factor(paste0("LCA-", predicted_class),
                 levels = paste0("LCA-",1:5)),
    
    subtype = factor(subtype,
                     levels = c("CN high","CN low","MSI","Notassigned","POLE"))
  )
# 确保 bmi_num 为 numeric（你的示例里已经有 bmi_num）
df <- df %>%
  mutate(
    bmi_num = as.numeric(bmi_num),                       # 如果已经是 numeric，这一步不会改变
    subtype = as.character(subtype),
    # 统一分型标签（去掉大小写/空格差异的问题），并设置顺序以便图形显示与原图一致
    subtype = case_when(
      grepl("^CN high$", subtype, ignore.case = TRUE) ~ "CN high",
      grepl("^CN low$", subtype, ignore.case = TRUE)  ~ "CN low",
      grepl("^MSI", subtype, ignore.case = TRUE)      ~ "MSI",
      grepl("^Notassign", subtype, ignore.case = TRUE) ~ "Notassigned",
      grepl("^POLE", subtype, ignore.case = TRUE)     ~ "POLE",
      TRUE ~ subtype
    ),
    subtype = factor(subtype, levels = c("CN high", "CN low", "MSI", "Notassigned", "POLE")),
    predicted_class = as.integer(as.character(predicted_class)), # 确保为 integer
    LCA = paste0("LCA-", predicted_class),
    LCA = factor(LCA, levels = paste0("LCA-", 1:5))
  ) %>%
  filter(!is.na(subtype) & !is.na(predicted_class) & !is.na(bmi_num))

# palette：五色（可按需替换）
palette_lca <- c(
  "LCA-1" = "#4874CB",  # 更明亮的蓝
  "LCA-2" = "#E54C5E",  # 鲜明红
  "LCA-3" = "#75BD42",  # 亮绿色
  "LCA-4" = "#A97BD8",  # 清透紫
  "LCA-5" = "#F2BA02"   # 明亮橙
)
palette_subtype <- c(
  "CN high"     = "#FEE796",  # 深钢蓝
  "CN low"      = "#F4B7BE",  # 中性灰
  "MSI"         = "#7CDED7",  # 冷绿
  "Notassigned" = "#8497B0",  # 灰紫（低饱和）
  "POLE"        = "#91AADF"   # 蓝青色
)
# ------------------------------
# 图 a: 每个 molecular subtype（CN high, CN low, MSI, Notassigned, POLE）内各 LCA 的比例
#      x = subtype, fill = LCA, position = "fill"
# ------------------------------
plot_a <- df %>%
  count(subtype, LCA) %>%
  group_by(subtype) %>%
  mutate(prop = n / sum(n)) %>%
  ggplot(aes(x = subtype, y = prop, fill = LCA)) +
  geom_col(width = 0.7, color = "gray40") +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = palette_lca, name = "LCA class") +
  labs(x = NULL, y = "Proportion", title = "Proportion of LCA classes within TCGA molecular subtypes") +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 0, vjust = 0.5, size = 11),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, size = 13)
  )

plot_a
# ------------------------------
# 图 b: 每个 LCA (LCA-1..LCA-5) 内不同 molecular subtype 的分布（即 LCA 为组，显示 subtype 的占比）
#      x = LCA, fill = subtype, position = "fill"
# ------------------------------
plot_b <- df %>%
  count(LCA, subtype) %>%
  group_by(LCA) %>%
  mutate(prop = n / sum(n)) %>%
  ggplot(aes(x = LCA, y = prop, fill = subtype)) +
  geom_col(width = 0.7, color = "gray40") +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = palette_subtype, name = "Molecular subtype") +
  labs(x = "LCA subtype", y = "Proportion", title = "Distribution of TCGA molecular subtypes across LCA classes") +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 0, vjust = 0.5, size = 11),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, size = 13)
  )

plot_b
# ------------------------------
# 图 d: BMI distribution by LCA — boxplot + points，并计算 Kruskal-Wallis p 值
# ------------------------------
# Kruskal-Wallis test（若需要 pairwise 可进一步做 Dunn）
kw <- kruskal.test(bmi_num ~ predicted_class, data = df)
kw_p <- kw$p.value
kw_p_text <- paste0("Kruskal p = ", signif(kw_p, 3))

plot_d <- ggplot(df, aes(x = LCA, y = bmi_num, fill = LCA)) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.6,
    alpha = 1,
    colour = "black",
    linewidth = 0.6
  ) +
  geom_jitter(width = 0.12, size = 1.3, alpha = 0.5) +
  scale_fill_manual(values = palette_lca, guide = "none") +
  labs(
    x = "LCA subtype",
    y = "BMI (kg/m²)"
  ) +
  theme_classic(base_size = 15) +  # 字体整体放大
  theme(
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.8
    ),
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 16)
  )

plot_d
# ------------------------------
# 图 e: 在每个 molecular subtype 内，比较不同 LCA 的 BMI（即针对 CN high、CN low、MSI、Notassigned、POLE 各作一小图）
#       使用 facet_wrap，每个 facet 内 x 仍为 LCA
# ------------------------------
# 只保留 top5 molecular subtypes（示例中即上面那五类）
subtypes_to_plot <- c("CN high", "CN low", "MSI", "Notassigned", "POLE")

plot_e <- ggplot(df, aes(x = LCA, y = bmi_num, fill = LCA)) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.6,
    alpha = 1,
    colour = "black",
    linewidth = 0.6
  ) +
  geom_jitter(width = 0.12, size = 1.3, alpha = 0.5) +
  facet_wrap(~subtype, nrow = 1) +
  scale_fill_manual(values = palette_lca, guide = "none") +
  labs(
    x = "LCA subtype",
    y = "BMI (kg/m²)"
  ) +
  theme_classic(base_size = 15) +
  theme(
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.8
    ),
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 16),
    strip.background = element_blank(),
    strip.text = element_text(size = 15)
  )

plot_e

plot_e
# ------------------------------
# 将图 a,b,d,e 组合并排版（按你给的示意：左上 a, 左中 b, 右上 d, 底部 e）
# 这里用 patchwork 进行组合（你可以按需调整布局）
# ------------------------------
# 一个建议的组合布局： a (top-left), d (top-right); b (mid-left spanning?), e (bottom wide)
combined <- (plot_a + plot_d) / (plot_b + plot_e + plot_layout(ncol = 1, heights = c(1))) +
  plot_layout(heights = c(1, 1.2)) +
  plot_annotation(title = "Figure panels a, b, d, e")

# 显示
print(combined)

# 保存到文件
ggsave("figure_abde_combined.png", combined, width = 16, height = 12, dpi = 300)
# 分别保存单图（可选）
ggsave("plot_a.png", plot_a, width = 6, height = 4, dpi = 300)
ggsave("plot_b.png", plot_b, width = 6, height = 4, dpi = 300)
ggsave("plot_d.png", plot_d, width = 6, height = 4, dpi = 300)
ggsave("plot_e.png", plot_e, width = 14, height = 4, dpi = 300)

# 控制台输出 kruskal-wallis 结果（便于记录）
print(kw)