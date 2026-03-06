# 依赖包
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
if (!requireNamespace("cmprsk", quietly = TRUE)) install.packages("cmprsk")
library(cmprsk)
library(ggplot2)

# 1) 计算非参数 CIF
ci <- cuminc(ftime = df2$time, fstatus = df2$status, group = df2$LCA_class, cencode = 0)

# 2) 把 cuminc 输出拆成 tidy 数据框
ci_names <- names(ci)

df_list <- lapply(seq_along(ci), function(i) {
  el <- ci[[i]]
  
  # 只保留真正的 CIF 曲线（必须是 list，且含 time 和 est）
  if (!is.list(el)) return(NULL)
  if (!all(c("time", "est") %in% names(el))) return(NULL)
  
  data.frame(
    name = ci_names[i],
    time_months = el$time,
    est = el$est,
    stringsAsFactors = FALSE
  )
})

df_cif <- do.call(rbind, df_list)


# 3) 从 name 中稳健解析 event 与 class label
#    兼容 "Class1 1", "1 Class1", "Class1:1" 等格式
parse_event <- function(nm) {
  m <- regmatches(nm, regexpr("[0-9]+\\s*$", nm))           # trailing digits
  if (length(m) && nzchar(m)) return(as.integer(trimws(m)))
  m2 <- regmatches(nm, regexpr("^[0-9]+", nm))
  if (length(m2) && nzchar(m2)) return(as.integer(trimws(m2)))
  return(NA_integer_)
}
parse_class <- function(nm) {
  # remove trailing digits and separators
  lab <- sub("[[:space:]]*[0-9]+\\s*$", "", nm)   # remove trailing digits
  lab <- sub("^[0-9]+[[:space:]]*", "", lab)     # remove leading digits if any
  trimws(lab)
}

df_cif$event <- vapply(df_cif$name, parse_event, integer(1))
df_cif$class <- vapply(df_cif$name, parse_class, character(1))

# 4) 清理并把时间转为 years（保留 numeric）
df_cif <- df_cif[!is.na(df_cif$event) & nzchar(df_cif$class), ]
df_cif$time_years <- df_cif$time_months / 12
df_cif$class <- factor(df_cif$class, levels = unique(df_cif$class))  # 保持出现顺序

# 5) 设定颜色与线型映射（若 class 超过颜色数会自动扩展）
nclass <- length(levels(df_cif$class))
base_colors <- c("#1f77b4","#d62728","#2ca02c","#9467bd","#8c564b","#e377c2","#7f7f7f","#bcbd22")
if (nclass > length(base_colors)) {
  cols <- grDevices::colorRampPalette(base_colors)(nclass)
} else {
  cols <- base_colors[seq_len(nclass)]
}
names(cols) <- levels(df_cif$class)

# 线型：event 1 -> solid, event 2 -> dashed; 若有其它 event 则用 dotted
df_cif$event_f <- factor(df_cif$event)
linetable <- c("1" = "solid", "2" = "dashed")
other_events <- setdiff(levels(df_cif$event_f), names(linetable))
if (length(other_events) > 0) {
  for (ev in other_events) linetable[[ev]] <- "dotted"
}

# 6) 画图（ggplot2，geom_step 保留阶梯形；size调整为期刊友好）
p <- ggplot(df_cif, aes(x = time_years, y = est, color = class, linetype = event_f)) +
  geom_step(size = 1.2, alpha = 0.95) +
  scale_color_manual(name = "LCA class", values = cols) +
  scale_linetype_manual(
    name = "Death cause",
    values = linetable,
    labels = c(
      "1" = "Cancer-specific death (event = 1)",
      "2" = "Other-cause death (event = 2)"
    )
  ) +
  coord_cartesian(
    xlim = c(0, max(df_cif$time_years, na.rm = TRUE)),
    ylim = c(0, NA)
  ) +
  labs(
    x = "Time (years)",
    y = "Cumulative incidence function",
    title = NULL
  ) +
  theme_classic(base_size = 18) +   # 关键：classic 显示实线坐标轴
  theme(
    # 去除网格
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    
    # 坐标轴线
    axis.line = element_line(color = "black", size = 1.2),
    
    # 坐标轴刻度
    axis.ticks = element_line(size = 1),
    axis.ticks.length = unit(0.25, "cm"),
    
    # 轴标题
    axis.title = element_text(size = 20, face = "bold"),
    axis.title.y = element_text(margin = margin(r = 12)),
    
    # 轴刻度文字
    axis.text = element_text(size = 18),
    
    # 图例
    legend.title = element_text(size = 16, face = "bold"),
    legend.text = element_text(size = 12),
    
    legend.position = c(0.01, 1),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = "white", color = NA),
    legend.box.background = element_rect(color = NA),
    legend.key.width = unit(1.4, "cm"),
    legend.key.height = unit(0.6, "cm")
  ) +
  guides(
    color = guide_legend(
      order = 1,
      override.aes = list(linetype = "solid", size = 1.4)
    ),
    linetype = guide_legend(
      order = 2,
      override.aes = list(color = "black", size = 1.4)
    )
  )
ggsave("CIF_by_LCA_ggplot.png", p, width = 7.5, height = 5.5, dpi = 300)
print(p)



# 只保留 event = 1
df_cif_cs <- df_cif[df_cif$event == 1, ]
p_cs <- ggplot(df_cif_cs,
               aes(x = time_years, y = est, color = class)) +
  geom_step(size = 1.2, alpha = 0.95) +
  scale_color_manual(name = "LCA class", values = cols) +
  coord_cartesian(
    xlim = c(0, max(df_cif_cs$time_years, na.rm = TRUE)),
    ylim = c(0, NA)
  ) +
  labs(
    x = "Time (years)",
    y = "Cumulative incidence",
    title = "Cancer-specific death"
  ) +
  theme_classic(base_size = 18) +   # 关键：显示实线坐标轴
  theme(
    # 去除所有网格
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
    plot.title = element_text(size = 20, face = "bold", hjust = 0),
    
    # 图例
    legend.title = element_text(size = 18, face = "bold"),
    legend.text = element_text(size = 16),
    legend.position = c(0.02, 0.98),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = "white", color = NA)
  )
ggsave("CIF_CancerSpecific.png", p_cs, width = 7.5, height = 5.5, dpi = 300)
print(p_cs)



# 只保留 event = 2
df_cif_oc <- df_cif[df_cif$event == 2, ]

p_oc <- ggplot(df_cif_oc,
               aes(x = time_years, y = est, color = class)) +
  geom_step(size = 1.2, alpha = 0.95) +
  scale_color_manual(name = "LCA class", values = cols) +
  coord_cartesian(
    xlim = c(0, max(df_cif_oc$time_years, na.rm = TRUE)),
    ylim = c(0, NA)
  ) +
  labs(
    x = "Time (years)",
    y = "Cumulative incidence",
    title = "Other-cause death"
  ) +
  theme_classic(base_size = 18) +   # 关键：显示实线坐标轴
  theme(
    # 去除所有网格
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
    plot.title = element_text(size = 20, face = "bold", hjust = 0),
    
    # 图例
    legend.title = element_text(size = 18, face = "bold"),
    legend.text = element_text(size = 16),
    legend.position = c(0.02, 0.98),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = "white", color = NA)
  )

ggsave("CIF_OtherCause.png", p_oc, width = 7.5, height = 5.5, dpi = 300)
print(p_oc)
