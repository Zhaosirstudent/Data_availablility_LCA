library(ggplot2)
library(dplyr)
library(patchwork)
library(survminer)
library(survival)

# --- 1. 数据过滤：仅提取死亡患者 ---
death_df <- final_df_clean %>% filter(cod_display != "Alive")

# --- 2. 绘制左侧饼图 (Index vs Non-index) ---


df_left <- death_df %>%
  mutate(cat_binary = case_when(
    cod_display == "Uterine Cancer" ~ "Endometrial Carcinoma",
    TRUE ~ "Non-EC"
  )) %>%
  mutate(cat_binary = factor(cat_binary,
                             levels = c("Endometrial Carcinoma", "Non-EC"))) %>%
  count(cat_binary) %>%
  mutate(
    perc = n / sum(n) * 100,
    label = paste0(cat_binary, "\n(", sprintf("%.1f", perc), "%)")
  )

p1 <- ggplot(df_left, aes(x = "", y = n, fill = cat_binary)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar("y", start = 2*pi) +   # 关键：从左侧开始
  theme_void() +
  scale_fill_manual(values = c(
    "Endometrial Carcinoma" = "#E6B800",
    "Non-EC" = "#D9AA7A"
  )) +
  geom_text(aes(label = label),
            position = position_stack(vjust = 0.5),
            size = 6) +
  labs(title = "a. Endometrial Carcinoma vs Non-EC Mortality") +
  theme(
    plot.title = element_text(hjust = 0, face = "bold", size = 18),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 9)
  )

p1
p1
# --- 3. 绘制中间饼图 (Detailed Non-Uterine) ---
# 如果没有安装请先： install.packages("ggrepel")
# 如果没有安装请先： install.packages("ggrepel")
library(dplyr)
library(ggplot2)

df_mid <- death_df %>%
  filter(cod_display != "Uterine Cancer") %>%
  count(cod_display) %>%
  mutate(perc = n / sum(n) * 100)

p2 <- ggplot(df_mid, aes(x = "", y = n, fill = cod_display)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar("y", start = 0) +
  theme_void() +
  scale_fill_brewer(palette = "Set3") +
  labs(fill = "Detailed Causes") +
  theme(
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 13)
  )

p2
# --- 4. 绘制右侧生存曲线 (OS vs CSS) ---
# 这里假设你的数据中有生存时间 survival_time，结局 status_os 和 status_css
# --- 4. 生存曲线 (OS vs CSS) ---

library(survival)
library(survminer)

# 建议直接基于已有 cod_display 生成状态变量
final_df_clean <- final_df_clean %>%
  mutate(
    # OS：只要不是 Alive 就算事件
    status_os = if_else(cod_display != "Alive", 1, 0),
    
    # CSS：死于子宫癌才算事件
    status_css = if_else(cod_display == "Uterine Cancer", 1, 0),
    
    survival_months = as.numeric(survival_months)
  ) %>%
  filter(!is.na(survival_months), survival_months > 0)

# 拟合模型
fit_os  <- survfit(Surv(survival_months, status_os) ~ 1, data = final_df_clean)
fit_css <- survfit(Surv(survival_months, status_css) ~ 1, data = final_df_clean)

# 创建 survfit 列表（关键修正）
fit_list <- list(
  "Overall Survival" = fit_os,
  "EC-specific Survival" = fit_css
)

# 合并绘图
p3 <- ggsurvplot_combine(
  fit_list,
  data = final_df_clean,
  combine = TRUE,
  palette = c("#2E9FDF", "#E7B800"),
  xlab = "Time (Months)",
  ylab = "Survival Probability",
  ylim = c(0.6, 1),
  ggtheme = theme_minimal(base_size = 16)
)

# 统一主题
p3$plot <- p3$plot +
  theme_classic(base_size = 18) +   # 使用 classic 显示实线坐标轴
  theme(
    # 去除所有网格线
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    
    # 坐标轴线加粗
    axis.line = element_line(color = "black", size = 1.2),
    
    # 坐标轴刻度
    axis.ticks = element_line(size = 1),
    axis.ticks.length = unit(0.25, "cm"),
    
    # 坐标轴标题
    axis.title = element_text(size = 20, face = "bold"),
    
    # 坐标轴刻度文字
    axis.text = element_text(size = 18),
    
    # 图例
    legend.title = element_blank(),
    legend.position = "top",
    legend.text = element_text(size = 18),
    
    # 图边距
    plot.margin = margin(15, 15, 10, 15)
  )
# --- 5. 组合排版 ---
# 使用 patchwork 将三个图组合在一起
# 注意：ggsurvplot 返回的是列表，需要用 $plot 提取
(p1 | p2 | p3$plot) + plot_layout(widths = c(1, 1, 1.5))
