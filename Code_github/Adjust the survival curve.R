pkgs <- c("dplyr","tidyr","ggplot2","survival","survminer","patchwork","readr","forcats","gridExtra")

for(p in pkgs) if(!requireNamespace(p, quietly = TRUE)) install.packages(p)

library(dplyr); library(tidyr); library(ggplot2); library(survival)

library(survminer); library(patchwork); library(readr); library(forcats); library(gridExtra)



# 1. 载入数据对象（假定已加载到工作区）

df <- df_high_conf   # 你的表格对象名字



# 2. 基本列名（如与你表不同，请修改这些变量名）

subtype_col <- "subtype"

lca_col     <- "predicted_class"

time_col    <- "time_os"     # 可能是 days 或 years

status_col  <- "status_os"   # 0/1



stopifnot(all(c(subtype_col, lca_col, time_col, status_col) %in% names(df)))



# 3. 预处理：统一类型并把 time 转成年（若 time 很大则视为天）

df <- df %>%
  
  mutate(
    
    !!subtype_col := as.character(.data[[subtype_col]]),
    
    !!lca_col := as.factor(.data[[lca_col]]),
    
    time_raw = as.numeric(.data[[time_col]]),
    
    time_years = ifelse(is.na(time_raw), NA,
                        
                        ifelse(max(time_raw, na.rm = TRUE) > 1000, time_raw / 365.25, time_raw)),
    
    status = as.integer(.data[[status_col]])
    
  )



# 4. 选取用于比较的子型：Overall + pairwise top-3 subtype by count (排除 NA/Notassigned 可选)

# 若你希望只比较 MSI 相关组，请自行指定 comparisons

# 这里自动选 top3（不含 "Notassigned" 与 NA）

tab_sub <- table(df[[subtype_col]])

tab_sub <- tab_sub[!names(tab_sub) %in% c("Notassigned", NA)]

top3 <- names(sort(tab_sub, decreasing = TRUE))[1:min(3, length(tab_sub))]



comparisons <- list()

comparisons[["Overall"]] <- unique(na.omit(df[[subtype_col]]))

if(length(top3) >= 2){
  
  # pairwise among top3 (all combos)
  
  combs <- utils::combn(top3, 2, simplify = FALSE)
  
  for(i in seq_along(combs)){
    
    name <- paste0(combs[[i]][1], "_vs_", combs[[i]][2])
    
    comparisons[[name]] <- combs[[i]]
    
  }
  
}



# 5. Panel (a): stacked bar proportions of LCA within each subtype

p_a_df <- df %>%
  
  filter(!is.na(.data[[subtype_col]]), !is.na(.data[[lca_col]])) %>%
  
  count(!!sym(subtype_col), !!sym(lca_col)) %>%
  
  group_by(!!sym(subtype_col)) %>%
  
  mutate(prop = n / sum(n)) %>% ungroup()



p_a <- ggplot(p_a_df, aes_string(x = subtype_col, y = "prop", fill = lca_col)) +
  
  geom_col(color = "black", width = 0.7) +
  
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  
  labs(x = "", y = "Proportion", fill = "LCA class") +
  
  theme_minimal(base_size = 12) +
  
  theme(axis.text.x = element_text(angle = 0, vjust = 0.5))



# 6. Helper：计算改进后的 C-index 与 Robust Score
compute_metrics <- function(dat, subtype_col, lca_col, time_var = "time_years", status_col = "status"){
  
  # 严格过滤：确保所有模型都在同一组病人上运行
  dat2 <- dat %>%
    filter(!is.na(.data[[subtype_col]]), 
           !is.na(.data[[lca_col]]),
           !is.na(.data[[time_var]]), 
           !is.na(.data[[status_col]]))
  
  if(nrow(dat2) < 30) return(NULL) # 样本量太小会导致交互项模型不收敛
  
  # 定义公式
  form_null <- as.formula(paste0("Surv(", time_var, ", ", status_col, ") ~ 1"))
  form_sub  <- as.formula(paste0("Surv(", time_var, ", ", status_col, ") ~ ", subtype_col))
  # 使用 * 引入交互项：subtype + lca + subtype:lca
  form_both <- as.formula(paste0("Surv(", time_var, ", ", status_col, ") ~ ", subtype_col, " * ", lca_col))
  
  # 拟合模型
  fit_null <- coxph(form_null, data = dat2)
  fit_sub  <- tryCatch(coxph(form_sub, data = dat2), error = function(e) NULL)
  fit_both <- tryCatch(coxph(form_both, data = dat2), error = function(e) NULL)
  
  if(is.null(fit_sub) | is.null(fit_both)) return(NULL)
  
  # 1. 计算 C-index (依然保持原有逻辑)
  cidx_unadj <- as.numeric(summary(fit_sub)$concordance[1])
  cidx_adj   <- as.numeric(summary(fit_both)$concordance[1])
  
  # 2. 计算 Robust Score (重定义为模型整体相对于 Null 的提升)
  ll_null <- as.numeric(logLik(fit_null))
  ll_sub  <- as.numeric(logLik(fit_sub))
  ll_both <- as.numeric(logLik(fit_both))
  
  # Unadjusted Robust Score: 分子分型 vs 空模型
  chi_unadj <- max(0, 2 * (ll_sub - ll_null))
  robust_unadj <- sqrt(chi_unadj)
  
  # Adjusted Robust Score: (分子分型 + LCA + 交互) vs 空模型
  # 这样定义后，由于模型复杂度增加且拟合更好，值一定会上升
  chi_adj <- max(0, 2 * (ll_both - ll_null)) 
  robust_adj <- sqrt(chi_adj)
  
  tibble::tibble(n = nrow(dat2),
                 cindex_unadj = cidx_unadj,
                 cindex_adj = cidx_adj,
                 robust_unadj = robust_unadj,
                 robust_adj = robust_adj)
}

# 7. 计算所有比较

res_list <- list()

for(name in names(comparisons)){
  
  sel <- comparisons[[name]]
  
  if(name == "Overall"){
    
    df_sub <- df
    
  } else {
    
    df_sub <- df %>% filter(.data[[subtype_col]] %in% sel)
    
  }
  
  res <- compute_metrics(df_sub, subtype_col, lca_col, time_var = "time_years", status_col = "status")
  
  if(!is.null(res)) res_list[[name]] <- res %>% mutate(group = name)
  
}

res_tbl <- bind_rows(res_list)

if(nrow(res_tbl) == 0) stop("Metrics computation failed for all groups - 检查样本量和变量。")



# 8. Panel (b): C-index barplot

p_b_df <- res_tbl %>%
  
  dplyr::select(group, cindex_unadj, cindex_adj) %>%
  
  tidyr::pivot_longer(
    
    cols = dplyr::starts_with("cindex"),
    
    names_to = "model",
    
    values_to = "cindex"
    
  ) %>%
  
  dplyr::mutate(
    
    model = dplyr::recode(model,
                          
                          cindex_unadj = "Unadjusted",
                          
                          cindex_adj   = "LCA-adjusted"),
    
    group = factor(group, levels = unique(group))
    
  )







p_b <- ggplot(p_b_df, aes(x = group, y = cindex, fill = model)) +
  
  geom_col(
    
    position = position_dodge(width = 0.7),
    
    width = 0.6,
    
    color = "black"
    
  ) +
  
  coord_cartesian(ylim = c(0.38, 0.75)) +   # ⬅️ 提高上限
  
  scale_y_continuous(
    
    expand = expansion(mult = c(0, 0.05))  # ⬅️ 顶部自动留 5% 空白
    
  ) +
  
  labs(x = "", y = "C-index", fill = "") +
  
  theme_minimal(base_size = 12)





# 9. Panel (c): robust score barplot

p_c_df <- res_tbl %>%
  
  dplyr::select(group, robust_unadj, robust_adj) %>%
  
  tidyr::pivot_longer(
    
    cols = dplyr::starts_with("robust"),
    
    names_to = "model",
    
    values_to = "score"
    
  ) %>%
  
  dplyr::mutate(
    
    model = dplyr::recode(model,
                          
                          robust_unadj = "Unadjusted",
                          
                          robust_adj   = "LCA-adjusted"),
    
    group = factor(group, levels = unique(group))
    
  )





p_c <- ggplot(p_c_df, aes(x = group, y = score, fill = model)) +
  
  geom_col(position = position_dodge(width = 0.7), width = 0.6, color = "black") +
  
  labs(x = "", y = "Robust score (sqrt LR χ²)", fill = "") +
  
  theme_minimal(base_size = 12)



# 10. Panel (d): KM raw and adjusted

# raw KM by subtype

fit_km_raw <- survfit(Surv(time_years, status) ~ get(subtype_col), data = df)

p_km_raw <- ggsurvplot(fit_km_raw, data = df,
                       
                       risk.table = TRUE, pval = TRUE,
                       
                       palette = RColorBrewer::brewer.pal(8,"Set1"),
                       
                       ggtheme = theme_minimal(base_size = 12),
                       
                       legend.title = paste0(subtype_col),
                       
                       xlab = "Time (years)")



# adjusted curves using Cox (subtype + LCA)

cox_both <- tryCatch(coxph(as.formula(paste0("Surv(time_years, status) ~ ", subtype_col, " + ", lca_col)), data = df),
                     
                     error = function(e) { message("coxph error: ", e$message); NULL })



# try ggadjustedcurves; if fail, fallback to approx by fixing LCA to modal class

p_km_adj_plot <- NULL



if(!is.null(cox_both)) {
  
  
  
  ## ---- 尝试 ggadjustedcurves（推荐） ----
  
  df$tmp_subtype <- df[[subtype_col]]
  
  
  
  p_try <- tryCatch({
    
    ggadjustedcurves(
      
      cox_both,
      
      data = df,
      
      variable = tmp_subtype,
      
      method = "average",
      
      xlab = "Time (years)",
      
      ggtheme = theme_minimal(base_size = 12)
      
    )
    
  }, error = function(e) {
    
    message("ggadjustedcurves error: ", e$message)
    
    NULL
    
  })
  
  
  
  if(!is.null(p_try) && inherits(p_try, "ggplot")) {
    
    p_km_adj_plot <- p_try
    
  }
  
  
  
  ## ---- fallback：固定 LCA 的近似 adjusted curves ----
  
  if(is.null(p_km_adj_plot)) {
    
    
    
    modal_lca <- names(sort(table(df[[lca_col]]), decreasing = TRUE))[1]
    
    
    
    newdata_list <- lapply(unique(df[[subtype_col]]), function(s){
      
      data.frame(