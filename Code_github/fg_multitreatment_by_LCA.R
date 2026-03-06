# -----------------------------------------------------------------------------
# fg_multitreatment_by_LCA.R
# - 目的：比较多类治疗（Surg_Only, Surg+Chem, Surg+Rad, Surg+Chem+Rad）
#   在不同 LCA 亚型内对癌症特异性死亡（event==1）的影响（Fine-Gray sdHR）
# - 输出：./out_FG_by_LCA/* 包含 CSV, PNG, RDS 等
# - 说明：脚本在可能发生共线/零方差时自动退化为 simpler model 并记录处理
# -----------------------------------------------------------------------------

# 0. 所需包检查
required_pkgs <- c("cmprsk","survival","dplyr","ggplot2","purrr","readr","tibble","broom")
missing_pkgs <- setdiff(required_pkgs, installed.packages()[, "Package"])
if(length(missing_pkgs)>0){
  stop("请先安装缺失 R 包：", paste(missing_pkgs, collapse=", "))
}
invisible(lapply(required_pkgs, library, character.only = TRUE))

# 1. 参数（请根据你的数据修改）
df <- df2                 # 数据框（请确保 df2 已加载）
cr_time_col <- "time"     # 随访时间列名
cr_status_col <- "event"  # 竞争风险状态：0=censor,1=cancer-death,2=other-death
lca_col <- "LCA_class"    # LCA 分组列名（factor）
treat_col_raw <- "treatment_type"  # 原始多水平治疗列名
# 你想纳入比较的治疗等级（顺序决定参考组，第一项为参考）
treat_levels <- c("Surg_Only","Surg+Chem","Surg+Rad","Surg+Chem+Rad")
# 调整协变量（亚组内模型中尽量精简，建议仅 age_cat/stage；视样本量再扩展）
covariates <- c("age_cat","stage","grade","histol","race")
# 输出目录
output_dir <- "./out_FG_by_LCA_treat_CSM_f"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 2. 预处理：筛选并设置治疗因子、LCA 因子
df[[treat_col_raw]] <- as.character(df[[treat_col_raw]])
# 仅保留我们关心的几类治疗（可根据需要保留 Other）
df <- df %>% filter(.data[[treat_col_raw]] %in% treat_levels)
df$treatment <- factor(df[[treat_col_raw]], levels = treat_levels)
df[[lca_col]] <- as.factor(df[[lca_col]])

# 记录基本样本数与事件数
write_csv(as.data.frame(table(df$treatment)), file.path(output_dir, "treatment_counts_raw.csv"))
write_csv(as.data.frame(table(df[[lca_col]])), file.path(output_dir, "LCA_counts_raw.csv"))

# 3. 阈值设置（可调整）
min_n_total <- 50      # 亚组最少样本数
min_events_total <- 5  # 亚组最少癌症死亡事件数
min_n_each_treatment <- 5  # 每种治疗最少样本数（用于绘图/说明）

# 4. 准备结果容器
fg_summary_list <- list()
fg_details <- list()

# 5. 子组循环：对于每个 LCA 亚型单独拟合 Fine–Gray
lca_levels <- levels(df[[lca_col]])
for(cls in lca_levels){
  cat("=== LCA:", cls, "===\n")
  df_sub <- df %>% filter(.data[[lca_col]] == cls)
  
  n_total <- nrow(df_sub)
  events_total <- sum(df_sub[[cr_status_col]] == 1, na.rm=TRUE)
  counts_by_treat <- table(df_sub$treatment)
  
  # 保存 meta
  meta <- tibble(subgroup = cls,
                 n_total = n_total,
                 events_total = events_total) %>%
    bind_cols(as_tibble(t(as.numeric(counts_by_treat)), .name_repair = "unique"))
  write_csv(meta, file.path(output_dir, paste0("meta_LCA_", cls, ".csv")))
  
  # 基本检查：样本与事件
  if(n_total < min_n_total || events_total < min_events_total){
    note <- paste0("skip_small (n=", n_total, ", events=", events_total, ")")
    message("Skipping ", cls, ": ", note)
    fg_summary_list[[cls]] <- tibble(LCA = cls, term = NA_character_, sdHR = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_, note = note)
    next
  }
  
  # 5.1 重新 set reference treatment
  df_sub$treatment <- relevel(df_sub$treatment, ref = treat_levels[1])
  
  # 5.2 先尝试调整模型： treatment + covariates
  # 建模矩阵：包含 treatment （会产生 intercept + 若干dummy），我们将丢弃截距以便 crr 使用非截距矩阵
  # 我们使用 model.matrix(~ treatment + covariates, data) 并去掉 "(Intercept)" 列
  mm_formula <- as.formula(paste0("~ treatment + ", paste(covariates, collapse = " + ")))
  mm_full <- tryCatch(model.matrix(mm_formula, data = df_sub), error=function(e) NULL)
  if(is.null(mm_full)){
    message("model.matrix failed for LCA ", cls, " -- skipping adjusted model.")
    mm_full <- NULL
  } else {
    # drop intercept column if present
    if("(Intercept)" %in% colnames(mm_full)) mm_full <- mm_full[, colnames(mm_full) != "(Intercept)", drop=FALSE]
  }
  
  # 5.3 QC 设计矩阵：移除零方差列，QR 检查列秩
  removed_cols <- character(0)
  fit_success <- FALSE
  fg_fit <- NULL
  
  if(!is.null(mm_full)){
    # drop zero-variance cols
    nzv <- apply(mm_full, 2, function(x) sd(x, na.rm=TRUE)==0)
    if(any(nzv)){
      removed_cols <- c(removed_cols, colnames(mm_full)[nzv])
      mm_full <- mm_full[, !nzv, drop=FALSE]
    }
    # QR 检查
    qr0 <- qr(mm_full)
    if(qr0$rank < ncol(mm_full)){
      piv <- qr0$pivot[seq_len(qr0$rank)]
      keep_cols <- colnames(mm_full)[piv]
      removed_cols <- c(removed_cols, setdiff(colnames(mm_full), keep_cols))
      mm_full <- mm_full[, keep_cols, drop=FALSE]
    }
    
    # 如果 mm_full 仍然有 treatment dummy 列，则尝试拟合 crr
    if(ncol(mm_full) >= 1 && any(grepl("^treatment", colnames(mm_full)))){
      # 确保没有 NA 行
      ok_rows <- complete.cases(mm_full, df_sub[[cr_time_col]], df_sub[[cr_status_col]])
      if(sum(ok_rows) < nrow(mm_full)){
        mm_full <- mm_full[ok_rows, , drop=FALSE]
        df_sub2 <- df_sub[ok_rows, , drop=FALSE]
      } else df_sub2 <- df_sub
      
      # 最后拟合 crr（捕获错误）
      fg_try <- tryCatch({
        cmprsk::crr(ftime = df_sub2[[cr_time_col]], fstatus = df_sub2[[cr_status_col]], cov1 = mm_full, failcode = 1)
      }, error = function(e) e)
      
      if(inherits(fg_try, "error")){
        message("Adjusted crr failed in ", cls, ": ", fg_try$message)
        fit_success <- FALSE
      } else {
        fg_fit <- fg_try
        fit_success <- TRUE
      }
    } else {
      # 没有 treatment 列，则不能 adjusted fit
      message("No treatment dummy left after QC in ", cls)
      fit_success <- FALSE
    }
  } # end if mm_full
  
  # 5.4 如果 adjusted 模型失败，则尝试回退：仅用 treatment（unadjusted）
  fallback_used <- FALSE
  if(!fit_success){
    message("Attempting fallback unadjusted (treatment only) crr for ", cls)
    mm_treat <- tryCatch(model.matrix(~ treatment, data = df_sub), error = function(e) NULL)
    if(!is.null(mm_treat)){
      if("(Intercept)" %in% colnames(mm_treat)) mm_treat <- mm_treat[, colnames(mm_treat) != "(Intercept)", drop=FALSE]
      # drop zero variance
      nzv2 <- apply(mm_treat, 2, function(x) sd(x, na.rm=TRUE)==0)
      if(any(nzv2)) mm_treat <- mm_treat[, !nzv2, drop=FALSE]
      if(ncol(mm_treat) >= 1){
        ok_rows <- complete.cases(mm_treat, df_sub[[cr_time_col]], df_sub[[cr_status_col]])
        df_sub2 <- df_sub[ok_rows, , drop=FALSE]; mm_treat2 <- mm_treat[ok_rows, , drop=FALSE]
        fg_try2 <- tryCatch({
          cmprsk::crr(ftime = df_sub2[[cr_time_col]], fstatus = df_sub2[[cr_status_col]], cov1 = mm_treat2, failcode = 1)
        }, error = function(e) e)
        if(!inherits(fg_try2, "error")){
          fg_fit <- fg_try2
          fit_success <- TRUE
          fallback_used <- TRUE
          removed_cols <- c(removed_cols, "fallback_to_treatment_only")
        } else {
          message("Unadjusted crr also failed in ", cls, ": ", fg_try2$message)
          fit_success <- FALSE
        }
      } else {
        message("No treatment dummy available in fallback for ", cls)
        fit_success <- FALSE
      }
    } else {
      fit_success <- FALSE
    }
  }
  
  # 5.5 如果还是失败，记录并跳过
  if(!fit_success || is.null(fg_fit)){
    note <- paste0("fg_failed; removed_cols=", paste(unique(removed_cols), collapse=";"))
    message("Final failure for ", cls, ": ", note)
    fg_summary_list[[cls]] <- tibble(LCA = cls, term = NA_character_, sdHR = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_, note = note)
    next
  }
  
  # 6. 从 fg_fit 提取 treatment 相关系数（可能为多个 dummy）
  coef_names <- names(fg_fit$coef)
  treat_idx <- grep("^treatment", coef_names)
  if(length(treat_idx) == 0){
    # 有时名字不以 "treatment" 开头，尝试包含 treatment_levels
    treat_idx <- which(sapply(coef_names, function(x) any(sapply(treat_levels, function(tl) grepl(tl, x)))))
  }
  if(length(treat_idx) == 0){
    note <- "no_treatment_coef_found"
    fg_summary_list[[cls]] <- tibble(LCA = cls, term = NA_character_, sdHR = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_, note = note)
    next
  }
  
  # 7. 逐个提取并存储
  for(i in treat_idx){
    beta <- as.numeric(fg_fit$coef[i])
    se <- sqrt(as.numeric(fg_fit$var[i, i]))
    z <- beta / se
    pval <- 2 * pnorm(-abs(z))
    sdHR <- exp(beta); lower <- exp(beta - 1.96*se); upper <- exp(beta + 1.96*se)
    term_name <- coef_names[i]
    # 规范化治疗名称（去掉前缀如 "treatment" 或 "treatmentSurg+Chem" -> "Surg+Chem"）
    treat_name <- gsub("^treatment", "", term_name)
    # 保存一行
    fg_summary_list[[paste0(cls, "_", treat_name)]] <- tibble(LCA = cls, term = treat_name, sdHR = sdHR, lower = lower, upper = upper, p = pval, n = n_total, events = events_total, removed_cols = paste(unique(removed_cols), collapse=";"), fallback = fallback_used)
  }
  
  # 8. 保存完整 fg_fit 和 summary 供复查
  saveRDS(fg_fit, file.path(output_dir, paste0("fg_fit_LCA_", cls, ".rds")))
  sink(file.path(output_dir, paste0("fg_summary_LCA_", cls, ".txt"))); print(summary(fg_fit)); sink()
  fg_details[[cls]] <- list(fit = fg_fit, removed_cols = unique(removed_cols), fallback = fallback_used)
  # 9. CIF 绘图（仅绘制 cancer death, group by treatment）
  cif_obj <- tryCatch(cmprsk::cuminc(ftime = df_sub[[cr_time_col]], fstatus = df_sub[[cr_status_col]], group = df_sub$treatment),
                      error = function(e) NULL)
  if(!is.null(cif_obj)){
    # 提取 event=1 曲线并整合
    cif_df <- purrr::imap_dfr(cif_obj, function(obj, nm){
      # nm 格式如 "treatmentlevel 1" 或 "0 1" 视 cuminc 输出而定；我们只保留末尾为 "1"
      if(grepl(" 1$|\\s1$", nm) && is.list(obj) && !is.null(obj$time)){
        treat_label <- gsub("\\s1$| 1$", "", nm)
        tibble(time = obj$time, est = obj$est, treatment = treat_label)
      } else NULL
    })
    if(nrow(cif_df)>0){
      p <- ggplot(cif_df, aes(x = time, y = est, color = treatment)) +
        geom_line(size = 1) +
        labs(title = paste0("CIF (cancer-specific death) in LCA ", cls),
             subtitle = paste0("n=", n_total, ", events=", events_total),
             x = "Time", y = "Cumulative incidence") +
        theme_minimal(base_size = 13)
      ggsave(file.path(output_dir, paste0("CIF_LCA_", cls, ".png")), p, width = 7, height = 5, dpi = 300)
    }
  }
  
} # end for each LCA

# 10. 合并结果、整理输出表格
fg_summary_df <- bind_rows(fg_summary_list)
# 清理 term 名（若为空则表示失败）
fg_summary_df <- bind_rows(fg_summary_list)

# 强制存在所有标准列
required_cols <- c("LCA","term","sdHR","lower","upper","p","note")

for(col in required_cols){
  if(!col %in% colnames(fg_summary_df)){
    fg_summary_df[[col]] <- NA
  }
}

fg_summary_df <- fg_summary_df %>%
  mutate(
    term = as.character(term),
    note = ifelse(is.na(note), "ok", note)
  )

readr::write_csv(fg_summary_df, file.path(output_dir, "FG_by_LCA_summary.csv"))

# ----------------------------
# 11. 单独为每个 LCA 画森林图并保存（替换原有 facet_wrap 代码）
# ----------------------------

# 确保 fg_summary_df 已存在且包含 sdHR, lower, upper, term, LCA
plot_df <- fg_summary_df %>% dplyr::filter(!is.na(sdHR) & !is.na(term) & term != "") 
if(nrow(plot_df) == 0){
  message("No FG results available to plot (all subgroups failed or no sdHR).")
} else {
  # 明确 term 的顺序（按你想要的显示顺序）
  treat_levels_plot <- c("Surg+Chem","Surg+Rad","Surg+Chem+Rad")
  # 颜色映射（只针对绘图中的三种治疗）
  treat_colors <- c("Surg+Chem" = "#7CDED7", "Surg+Rad" = "#ADD88D", "Surg+Chem+Rad" = "#FEDB61")
  
  # 统一保存尺寸（每张图相同）
  save_width <- 7.5   # 英寸，可按需修改
  save_height <- 5.0  # 英寸，可按需修改
  save_dpi <- 300
  
  # 逐 LCA 绘图
  lca_levels_plot <- unique(plot_df$LCA)
  for(cls in lca_levels_plot){
    sub <- plot_df %>% dplyr::filter(LCA == cls)
    if(nrow(sub) == 0){
      message("No rows to plot for LCA ", cls, " --> skip")
      next
    }
    # 保证 term 顺序（若某些 term 不在 treat_levels_plot，会把它们追加到末尾）
    other_terms <- setdiff(unique(as.character(sub$term)), treat_levels_plot)
    term_order <- c(intersect(treat_levels_plot, unique(as.character(sub$term))), other_terms)
    sub$term <- factor(sub$term, levels = rev(term_order)) # rev 用于 coord_flip 后保持从上到下的顺序
    
    # 计算 sdHR 显示区间（基于 lower/upper/sdHR），添加 padding
    numeric_vals <- c(sub$lower, sub$sdHR, sub$upper)
    numeric_vals <- numeric_vals[is.finite(numeric_vals)]
    if(length(numeric_vals) == 0){
      # 兜底
      lower_lim <- 0.5; upper_lim <- 2
    } else {
      min_val <- min(numeric_vals, na.rm=TRUE)
      max_val <- max(numeric_vals, na.rm=TRUE)
      # 防止 min_val 非正（HR 理应 >0），给予保护
      if(min_val <= 0) min_val <- min(numeric_vals[numeric_vals>0], na.rm=TRUE)
      # 如果仍 NA 或 NULL，赋默认
      if(is.infinite(min_val) || is.na(min_val)) min_val <- 0.5
      if(is.infinite(max_val) || is.na(max_val)) max_val <- 2
      pad <- (max_val - min_val) * 0.15
      if(pad == 0) pad <- max_val * 0.2 + 0.1
      lower_lim <- max(min_val - pad, 0.01)
      upper_lim <- max_val + pad
    }
    
    # 绘图主体：横向点区间图（每个 term 一条）
    p <- ggplot(sub, aes(x = term, y = sdHR, ymin = lower, ymax = upper, color = term)) +
      geom_pointrange(size = 0.8, fatten = 1.6, position = position_dodge(width = 0.2)) +
      geom_point(aes(y = sdHR), size = 3, shape = 16, position = position_dodge(width = 0.2)) +
      # 颜色仅针对我们定义的治疗名称，未定义的 term 使用黑色（通过 scale_* 的 limits 保证一致性）
      scale_color_manual(values = treat_colors, na.value = "black", breaks = names(treat_colors)) +
      # 虚线表示无效值（1），用实线边框显示全图边界
      geom_hline(yintercept = 1, linetype = "dashed", size = 0.6) +
      coord_flip() +
      scale_y_continuous(limits = c(lower_lim, upper_lim), expand = c(0,0)) +
      labs(title = paste0("Fine–Gray: treatment effect (sdHR) — LCA ", cls),
           x = "Treatment (vs Surg_Only)",
           y = "Subdistribution HR (cancer-specific death)") +
      theme_minimal(base_size = 14) +
      theme(
        # 四侧实线边框
        panel.border = element_rect(fill = NA, colour = "black", size = 0.7),
        # 轴线（x,y）实线
        axis.line = element_line(color = "black", size = 0.6),
        # 网格：保留水平细线方便读取，去掉垂直网格
        panel.grid.major.x = element_line(size = 0.35, linetype = "solid", colour = "grey90"),
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        # 字体与文本大小
        plot.title = element_text(size = 15, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 13),
        axis.text = element_text(size = 12),
        legend.position = "none", # 不显示图例（颜色即直接表明）
        plot.margin = margin(t = 8, r = 10, b = 8, l = 10)
      )
    
    # 文件名安全化
    fn <- paste0("FG_forest_LCA_", gsub("[^A-Za-z0-9_-]", "_", cls), ".png")
    ggsave(filename = file.path(output_dir, fn), plot = p,
           width = save_width, height = save_height, dpi = save_dpi, units = "in")
    message("Saved forest plot for ", cls, " -> ", file.path(output_dir, fn))
  } # end for each LCA
} # end else (has rows)

message("All done. Outputs saved to: ", normalizePath(output_dir))



# ----------------------------
# 绘制并保存：每个 LCA 单独的 CIF (cancer-specific death)
# ----------------------------
library(ggplot2)
library(dplyr)
library(purrr)

# 颜色映射（若需不同映射，可在这里修改）
color_map <- c(
  "Surg_Only" = "#E27D7D",      # surgery only 改为指定红色
  "Surg+Chem" = "#7CDED7",
  "Surg+Rad"  = "#ADD88D",
  "Surg+Chem+Rad" = "#FEDB61"
)
# 保存设置（统一尺寸）
save_width  <- 7.5   # inch
save_height <- 5.0   # inch
save_dpi    <- 300

# LCA 水平（根据你的数据框）
lca_levels_plot <- levels(df[[lca_col]])
if(is.null(lca_levels_plot)) lca_levels_plot <- unique(df[[lca_col]])

for(cls in lca_levels_plot){
  message("Plotting CIF for LCA: ", cls)
  df_sub <- df %>% filter(.data[[lca_col]] == cls)
  if(nrow(df_sub) == 0){
    message("  -> no rows for this LCA, skip.")
    next
  }
  # 需要至少有一个 event==1 的观察，否则 cuminc 会失败或无曲线
  if(sum(df_sub[[cr_status_col]] == 1, na.rm = TRUE) == 0){
    message("  -> no cancer-death events for this LCA, skip.")
    next
  }
  
  # 计算 cuminc（分组按 treatment）
  cif_obj <- tryCatch(
    cmprsk::cuminc(ftime = df_sub[[cr_time_col]], fstatus = df_sub[[cr_status_col]], group = df_sub$treatment),
    error = function(e) { message("  cuminc error: ", e$message); NULL }
  )
  if(is.null(cif_obj)){
    message("  -> cuminc failed for LCA ", cls, ", skip.")
    next
  }
  
  # 提取 event == 1 的曲线（cuminc 名称通常以 " <group> 1" 结尾）
  cif_df <- purrr::imap_dfr(cif_obj, function(obj, nm){
    # 只保留表示 event==1 的项（名称以空格加 "1" 结尾）
    if(grepl("\\s1$|\\s1\\.$", nm) && is.list(obj) && !is.null(obj$time)){
      treat_label <- gsub("\\s1$|\\s1\\.$", "", nm)  # 去掉结尾的 " 1"
      tibble(time = obj$time, est = obj$est, treatment = treat_label)
    } else {
      NULL
    }
  })
  
  if(nrow(cif_df) == 0){
    message("  -> no event==1 curves extracted for LCA ", cls, ", skip.")
    next
  }
  
  # 保证 treatment 的显示顺序（按 color_map 的顺序优先）
  present_treats <- unique(cif_df$treatment)
  # 取 color_map 中存在且在当前数据中的顺序，再追加其他可能的 treatment
  order_base <- intersect(names(color_map), present_treats)
  other_treats <- setdiff(present_treats, order_base)
  treat_levels_plot_ordered <- c(order_base, other_treats)
  cif_df$treatment <- factor(cif_df$treatment, levels = treat_levels_plot_ordered)
  
  # y 轴上限：取最大估计并留 5% margin，但不超过 1
  y_max_val <- min(1, max(cif_df$est, na.rm = TRUE) * 1.05)
  # x 轴上限：最大时间加少量 margin
  x_max_val <- max(cif_df$time, na.rm = TRUE)
  x_max_plot <- x_max_val * 1.02
  
  # 若 color_map 中有 treatments 不在当前数据，会自动忽略
  colors_used <- color_map[intersect(names(color_map), as.character(levels(cif_df$treatment)))]
  # 若当前数据中存在未列入 color_map 的 treatment，为其分配灰色
  missing_cols <- setdiff(as.character(levels(cif_df$treatment)), names(colors_used))
  if(length(missing_cols) > 0){
    add_cols <- setNames(rep("grey40", length(missing_cols)), missing_cols)
    colors_used <- c(colors_used, add_cols)
  }
  
  # 绘图
  p_cif <- ggplot(cif_df, aes(x = time, y = est, color = treatment)) +
    geom_step(size = 1.05, direction = "hv") +
    scale_color_manual(values = colors_used, name = "Treatment") +
    labs(title = paste0(" ", cls),
         subtitle = paste0("n=", nrow(df_sub), ", cancer-death=", sum(df_sub[[cr_status_col]]==1, na.rm=TRUE)),
         x = "Time", y = "Cumulative incidence (CSM)") +
    coord_cartesian(xlim = c(0, x_max_plot), ylim = c(0, y_max_val), expand = FALSE) +
    theme_minimal(base_size = 13) +
    theme(
      # 四周实线边框（包括右上/右侧）
      panel.border = element_rect(fill = NA, colour = "black", size = 0.7),
      # 轴线实线（底部/左侧），配合 panel.border 可看到完整实线边框
      axis.line = element_line(colour = "black", size = 0.6),
      # 网格：保留水平细线以便读取，去掉垂直网格
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(size = 0.35, colour = "grey90"),
      panel.grid.minor = element_blank(),
      plot.title = element_text(size = 15, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 11),
      axis.title = element_text(size = 13),
      axis.text = element_text(size = 11),
      legend.position = "right",
      legend.title = element_text(size = 11),
      legend.text = element_text(size = 10),
      plot.margin = margin(8, 10, 8, 10)
    )
  
  # 保存（统一尺寸）
  fn <- paste0("CIF_LCA_", gsub("[^A-Za-z0-9_-]", "_", cls), ".png")
  ggsave(filename = file.path(output_dir, fn), plot = p_cif,
         width = save_width, height = save_height, dpi = save_dpi, units = "in")
  message("  Saved -> ", file.path(output_dir, fn))
} # end for each LCA
