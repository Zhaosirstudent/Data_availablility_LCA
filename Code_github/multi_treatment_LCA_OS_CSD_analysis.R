# ================================================================
# multi_treatment_LCA_OS_CSD_analysis.R
# - Compare multiple treatments across LCA subgroups for OS and CSD
# - Path A: multinomial IPTW + weighted Cox (OS) + weighted cause-specific Cox (CSD)
# - Path B: subgroup Fine-Gray (sdHR) + CIF per treatment (within each LCA)
# - Outputs: CSVs, PNGs, RDS in output_dir
# ================================================================

# ---------- 0. packages ----------
required_pkgs <- c("survival","cmprsk","nnet","cobalt","dplyr","ggplot2","purrr","readr","broom","tibble")
miss <- setdiff(required_pkgs, installed.packages()[, "Package"])
if(length(miss)>0) stop("Install packages first: ", paste(miss, collapse=", "))
lapply(required_pkgs, library, character.only = TRUE)

# ---------- 1. user params (CHECK THESE) ----------
df <- df2                      # your data frame
time_col <- "time"             # overall follow-up time (numeric)
status_os_col <- "status_any"  # OS event 0/1
cr_time_col <- "time"
cr_status_col <- "event"       # 0=censor,1=cancer-death,2=other-death
lca_col <- "LCA_class"         # factor
treat_col_raw <- "treatment_type"  # multi-level treatment var in df
# desired treatment levels (explicit order, ref will be first)
treat_levels <- c("Surg_Only", "Surg+Chem", "Surg+Rad", "Surg+Chem+Rad")
# baseline covariates for PS & adjustments
covariates <- c("age_cat","stage","grade","histol","race")
output_dir <- "./out_multitreat_LCA_f_03"
if(!dir.exists(output_dir)) dir.create(output_dir, recursive=TRUE)

# ---------- 2. prepare treatment factor ----------
# Keep only desired levels (or include Other if you wish)
df[[treat_col_raw]] <- as.character(df[[treat_col_raw]])
# filter to selected treatments (drop Other/Unknown) OR keep them as separate level if you want
df <- df %>% filter(.data[[treat_col_raw]] %in% treat_levels)
df[[treat_col_raw]] <- factor(df[[treat_col_raw]], levels = treat_levels)
table(df[[treat_col_raw]])

# create short name treatment factor
df$treatment <- df[[treat_col_raw]]

# ---------- 3. descriptive counts ----------
tab_treat <- table(df$treatment)
write.csv(as.data.frame(tab_treat), file=file.path(output_dir,"treatment_counts.csv"), row.names=FALSE)

# ---------- 4. PATH A: multinomial PS -> stabilized weights ----------
# 4.1 estimate PS with multinom
ps_formula <- as.formula(paste0("treatment ~ ", paste(covariates, collapse=" + ")))
ps_mod <- nnet::multinom(ps_formula, data = df, trace = FALSE, Hess = TRUE)
# predicted probs: matrix n x K (columns in treatment levels order)
ps_mat <- predict(ps_mod, type = "probs")  # if single obs, returns vector; ensure matrix
if(is.vector(ps_mat)) ps_mat <- matrix(ps_mat, nrow=1)
colnames(ps_mat) <- colnames(ps_mat) # treatment level names

# 4.2 attach ps for chosen treatment level for each subject
# ensure column order same as treatment levels
ps_mat <- ps_mat[, treat_levels, drop=FALSE]
df$ps_multin <- NA_real_
for(i in seq_len(nrow(df))){
  lev <- as.character(df$treatment[i])
  df$ps_multin[i] <- ps_mat[i, lev]
}

# 4.3 stabilized weights: p_treat / ps_i_t
marginal_p <- prop.table(table(df$treatment))
df$stabilized_wt <- NA_real_
for(i in seq_len(nrow(df))){
  lev <- as.character(df$treatment[i])
  p_t <- as.numeric(marginal_p[lev])
  df$stabilized_wt[i] <- p_t / df$ps_multin[i]
}
# truncate at 1st and 99th percentile
qlo <- quantile(df$stabilized_wt, 0.01, na.rm=TRUE); qhi <- quantile(df$stabilized_wt,0.99,na.rm=TRUE)
df$wt_trunc <- pmin(pmax(df$stabilized_wt, qlo), qhi)

# save PS summary
write.csv(data.frame(min_ps = min(df$ps_multin,na.rm=TRUE),
                     q01 = quantile(df$ps_multin,0.01,na.rm=TRUE),
                     median = median(df$ps_multin,na.rm=TRUE),
                     mean = mean(df$ps_multin,na.rm=TRUE),
                     q99 = quantile(df$ps_multin,0.99,na.rm=TRUE),
                     max_ps = max(df$ps_multin,na.rm=TRUE)),
          file = file.path(output_dir,"ps_multin_summary.csv"), row.names = FALSE)

# 4.4 balance check (multinomial support)
# cobalt can accept a factor treatment & weights for balance
bal <- cobalt::bal.tab(ps_formula, data = df, weights = df$wt_trunc, m.threshold = 0.1, un = TRUE)
saveRDS(bal, file = file.path(output_dir, "bal_multin.rds"))
# export balance table if present
if(!is.null(bal$Balance)) write.csv(as.data.frame(bal$Balance), file.path(output_dir,"balance_multin.csv"))

# ---------- 5. PATH A: weighted Cox for OS (multinomial IPTW) ----------
# model: include treatment as factor (ref = Surg_Only) and LCA interaction if desired
df$treatment <- relevel(df$treatment, ref = "Surg_Only")
cox_formula_os <- as.formula(paste0("Surv(", time_col, ",", status_os_col, ") ~ treatment * ", lca_col, " + ", paste(covariates, collapse=" + ")))
cox_w_os <- tryCatch({
  coxph(cox_formula_os, data = df, weights = wt_trunc, robust = TRUE, ties="efron")
}, error=function(e){
  stop("weighted Cox (OS) failed: ", e$message)
})
sink(file.path(output_dir,"cox_weighted_OS_summary.txt")); print(summary(cox_w_os)); sink()
saveRDS(cox_w_os, file.path(output_dir,"cox_weighted_OS.rds"))

# ---------- 6. PATH A: weighted cause-specific Cox for cancer-specific hazard ----------
# construct event indicator: event_cs = 1 if cr_status==1 else 0 (censor both 0 and other-death)
df$event_cs <- as.integer(df[[cr_status_col]] == 1)
cox_formula_cs <- as.formula(paste0("Surv(", cr_time_col, ", event_cs) ~ treatment * ", lca_col, " + ", paste(covariates, collapse=" + ")))
cox_w_cs <- tryCatch({
  coxph(cox_formula_cs, data = df, weights = wt_trunc, robust = TRUE, ties="efron")
}, error=function(e){
  message("weighted cause-specific Cox failed: ", e$message); NULL
})
if(!is.null(cox_w_cs)){ sink(file.path(output_dir,"cox_weighted_CS_summary.txt")); print(summary(cox_w_cs)); sink(); saveRDS(cox_w_cs, file.path(output_dir,"cox_weighted_CS.rds")) }

# NOTE: cause-specific Cox (weighted) estimates cause-specific hazards; it is not identical to subdistribution HR from Fine-Gray,
# but provides a weighted comparison for cancer-specific hazard under IPTW framework.

# ---------- 7. PATH B: subgroup Fine-Gray (within each LCA) for sdHR ----------
# For each LCA level, fit crr with treatment dummies + covariates (if feasible).
lca_levels <- levels(factor(df[[lca_col]]))
fg_rows <- list()
for(cls in lca_levels){
  df_sub <- df %>% filter(.data[[lca_col]] == cls)
  n_total <- nrow(df_sub); n_treat_each <- table(df_sub$treatment)
  events_cancer <- sum(df_sub[[cr_status_col]] == 1, na.rm=TRUE)
  # require minimal size & events
  if(n_total < 50 || events_cancer < 5){
    fg_rows[[cls]] <- tibble(subgroup = cls, note = "too small", sdHR = NA, lower=NA, upper=NA, p=NA, n=n_total, events=events_cancer)
    next
  }
  # build model matrix: treatment dummies + covariates, no intercept
  mm <- model.matrix(as.formula(paste0("~ treatment + ", paste(covariates, collapse=" + "), " -1")), data = df_sub)
  # drop zero-variance cols and detect collinearity
  nzv <- apply(mm,2,var,na.rm=TRUE)==0
  if(any(nzv)) mm <- mm[, !nzv, drop=FALSE]
  qr0 <- qr(mm); rank0 <- qr0$rank
  if(rank0 < ncol(mm)){
    piv <- qr0$pivot[seq_len(rank0)]
    mm <- mm[, piv, drop=FALSE]
  }
  # ensure at least treatment columns present
  treat_idx <- grep("^treatment", colnames(mm))
  if(length(treat_idx)==0){
    fg_rows[[cls]] <- tibble(subgroup=cls, note="no treatment dummy after QC", sdHR=NA, lower=NA, upper=NA, p=NA, n=n_total, events=events_cancer)
    next
  }
  # fit crr
  fg_fit <- tryCatch({
    cmprsk::crr(ftime = df_sub[[cr_time_col]], fstatus = df_sub[[cr_status_col]], cov1 = mm, failcode = 1)
  }, error = function(e) {
    message("crr error in subgroup ", cls, ": ", e$message)
    NULL
  })
  if(is.null(fg_fit)){
    fg_rows[[cls]] <- tibble(subgroup=cls, note="crr_fail", sdHR=NA, lower=NA, upper=NA, p=NA, n=n_total, events=events_cancer)
    next
  }
  # identify treatment coefficients indices (first matching "treatment")
  cn <- names(fg_fit$coef)
  ti <- grep("^treatment", cn)
  # if multiple treatment dummies (multiclass), compute contrasts vs reference (Surg_Only)
  # assume first level "treatmentSurg_Only" may be present; if reference dropped then adjustments needed
  # extract first non-reference treatment coefficient if present
  # Here, for summary, we will save all treatment sdHRs
  for(j in ti){
    beta <- fg_fit$coef[j]; se <- sqrt(fg_fit$var[j,j]); z <- beta/se; pval <- 2*pnorm(-abs(z))
    sdHR <- exp(beta); lower <- exp(beta - 1.96*se); upper <- exp(beta + 1.96*se)
    fg_rows[[paste0(cls,"_",cn[j])]] <- tibble(subgroup=cls, term=cn[j], sdHR=sdHR, lower=lower, upper=upper, p=pval, n=n_total, events=events_cancer)
  }
  # save fit
  saveRDS(fg_fit, file = file.path(output_dir, paste0("fg_subgroup_", cls, ".rds")))
  # CIF plot for this subgroup (only event=1 curves)
  cif_obj <- cmprsk::cuminc(ftime = df_sub[[cr_time_col]], fstatus = df_sub[[cr_status_col]], group = df_sub$treatment)
  # extract only event=1 curves
  cif_df <- purrr::imap_dfr(cif_obj, function(obj, nm){
    if(grepl(" 1$", nm) && is.list(obj) && !is.null(obj$time)){
      tibble(time=obj$time, est=obj$est, curve = ifelse(grepl("^0 ", nm), "NoChemo", gsub(" 1$","",nm)))
    } else NULL
  })
  if(nrow(cif_df)>0){
    p <- ggplot(cif_df, aes(x=time, y=est, color=curve)) + geom_line() +
      labs(title=paste0("CIF (cancer death) by treatment in LCA ", cls),
           subtitle = paste0("n=", n_total, ", events=", events_cancer),
           x="Time", y="Cumulative incidence") + theme_minimal()
    ggsave(file.path(output_dir, paste0("CIF_LCA_", cls, ".png")), p, width=7, height=5, dpi=300)
  }
} # end for

# collect FG results
fg_summary <- bind_rows(fg_rows)
readr::write_csv(fg_summary, file.path(output_dir,"FG_subgroup_results.csv"))

# ---------- 8. Forest plot for OS (from weighted Cox) ----------
# To summarize treatment effect by LCA for OS, compute contrasts: for each LCA level and each treatment vs ref, get HR and CI
# We extract coef table and compute exp(coef) for relevant interactions and main effects
cox_tab <- broom::tidy(cox_w_os, conf.int=TRUE, exponentiate=TRUE)
write.csv(cox_tab, file=file.path(output_dir,"cox_weighted_OS_coefs.csv"), row.names=FALSE)


library(ggplot2)
library(tibble)

# 参数（脚本上已有的变量）
# cox_w_os       : 已拟合的带权 Cox 模型对象
# lca_levels     : 向量，例如 paste0("Class", 1:5)
# treat_levels   : 向量，例如 c("Surg_Only","Surg+Chem","Surg+Rad","Surg+Chem+Rad")
# lca_col        : LCA 列名字符串，例如 "LCA_class"
# output_dir     : 保存路径
# 保存尺寸
save_width  <- 10
save_height <- 6
save_dpi    <- 300

# 颜色映射（你指定的）
color_map <- c(
  "Surg+Chem"     = "#7CDED7",
  "Surg+Rad"      = "#ADD88D",
  "Surg+Chem+Rad" = "#FEDB61"
)

# 新的函数：在 log-scale 上正确合并主效应与交互项，并计算联合 SE -> HR & CI
get_treatment_hr_by_lca <- function(model, lca_levels, treat_levels, lca_col_name) {
  # 提取原始系数（log-hazard）与协方差矩阵
  coefs <- coef(model)              # named numeric vector of log-coefs
  V     <- tryCatch(vcov(model), error = function(e) NULL)  # var-cov matrix (may be NULL)
  res <- list()
  
  for(l in lca_levels){
    for(t in treat_levels[-1]) { # exclude reference treatment (first level)
      # term names used by model: paste0("treatment",t) and paste0("treatment",t, ":", lca_col, l)
      term_t     <- paste0("treatment", t)
      inter_term <- paste0("treatment", t, ":", lca_col_name, l)
      
      # log-coefficients (beta); if missing, treat as 0
      beta_t     <- if(term_t %in% names(coefs)) coefs[term_t] else 0
      beta_inter <- if(inter_term %in% names(coefs)) coefs[inter_term] else 0
      
      # variances and covariance (if V available)
      if(!is.null(V)){
        var_t     <- if(term_t %in% rownames(V)) V[term_t, term_t] else 0
        var_int   <- if(inter_term %in% rownames(V)) V[inter_term, inter_term] else 0
        cov_ti    <- if(term_t %in% rownames(V) && inter_term %in% rownames(V)) V[term_t, inter_term] else 0
      } else {
        var_t <- var_int <- cov_ti <- NA_real_
      }
      
      beta_sum <- beta_t + beta_inter
      # compute SE of linear combination (if V present)
      if(!is.null(V) && all(is.finite(c(var_t, var_int, cov_ti)))){
        se_sum <- sqrt(var_t + var_int + 2 * cov_ti)
      } else {
        se_sum <- NA_real_
      }
      
      # compute HR and CI on exp scale (only if se available)
      hr    <- exp(beta_sum)
      if(!is.na(se_sum) && se_sum > 0 && is.finite(se_sum)){
        lower <- exp(beta_sum - 1.96 * se_sum)
        upper <- exp(beta_sum + 1.96 * se_sum)
        z     <- beta_sum / se_sum
        pval  <- 2 * pnorm(-abs(z))
      } else {
        lower <- NA_real_
        upper <- NA_real_
        pval  <- NA_real_
      }
      
      res[[paste(l,t,sep="_")]] <- tibble(LCA = l,
                                          treatment = t,
                                          hr = hr,
                                          lower = lower,
                                          upper = upper,
                                          p = pval)
    }
  }
  bind_rows(res)
}

# 生成 forest_df（注意传入 lca_col 变量名）
# ensure lca_levels and treat_levels exist in the environment (they were defined earlier in your script)
forest_df <- get_treatment_hr_by_lca(cox_w_os, lca_levels, treat_levels, lca_col)

# 保存中间数据（可选）
readr::write_csv(forest_df, file.path(output_dir, "OS_forest_data_corrected.csv"))

# ---------- 绘图准备与稳健处理 ----------
# 确保 treatment 因子顺序一致（用于 y 轴顺序）
forest_df$treatment <- factor(forest_df$treatment,
                              levels = c("Surg+Chem","Surg+Rad","Surg+Chem+Rad"))

# 过滤掉无法绘制的行（NA / 非有限 / 非正数）
forest_df <- forest_df %>%
  filter(!is.na(hr) & !is.na(lower) & !is.na(upper)) %>%
  filter(is.finite(hr) & is.finite(lower) & is.finite(upper)) %>%
  filter(hr > 0 & lower > 0 & upper > 0)

# 如果某 LCA 没有数据，提醒并跳过
if(nrow(forest_df) == 0) stop("No valid HR/CI rows found in forest_df after cleaning.")

# 循环绘制每个 LCA 的单张森林图（四周实线、轴线实线、指定颜色）
for(cls in unique(forest_df$LCA)){
  df_sub <- forest_df %>% filter(LCA == cls)
  if(nrow(df_sub) == 0) {
    message("No rows for ", cls, " -> skip")
    next
  }
  
  # 计算绘图用的数值范围（HR轴），保护性 padding
  vals <- c(df_sub$lower, df_sub$hr, df_sub$upper)
  vals <- vals[is.finite(vals)]
  xmin <- max(min(vals, na.rm = TRUE), 1e-3)
  xmax <- max(vals, na.rm = TRUE)
  x_range <- xmax - xmin
  if(is.na(x_range) || x_range <= 0){
    xmin_plot <- max(1e-3, xmin * 0.5)
    xmax_plot <- xmax * 1.8
  } else {
    pad <- max(0.20 * x_range, 0.2)
    xmin_plot <- max(1e-3, xmin - pad)
    xmax_plot <- xmax + pad
  }
  if((xmax_plot - xmin_plot) < 0.3){
    xmin_plot <- min(0.5, xmin_plot)
    xmax_plot <- max(1.8, xmax_plot)
  }
  
  # 绘图（coord_flip 之后图形为常见森林图横向）
  p_cls <- ggplot(df_sub, aes(x = treatment, y = hr, ymin = lower, ymax = upper, color = treatment)) +
    geom_hline(yintercept = 1, linetype = "dashed", size = 0.8) +    # reference line
    geom_pointrange(size = 0.9, fatten = 2) +                        # point + error bar
    scale_color_manual(values = color_map, na.value = "black") +
    scale_x_discrete(expand = expansion(add = c(0.5, 0.5))) +
    scale_y_continuous(limits = c(xmin_plot, xmax_plot), expand = c(0,0)) +
    coord_flip(clip = "off") +
    labs(title = paste0("OS: ", cls),
         x = NULL,
         y = "Hazard Ratio (vs Surg_Only)") +
    theme_minimal(base_size = 14) +
    theme(
      panel.border = element_rect(fill = NA, colour = "black", size = 0.9),   # 四周实线边框（含右/上/下/左）
      axis.line = element_line(colour = "black", size = 0.7),                # x,y轴实线
      panel.grid = element_blank(),
      plot.title = element_text(size = 15, face = "bold", hjust = 0.5),
      axis.text = element_text(size = 12),
      axis.title = element_text(size = 13),
      legend.position = "none",
      plot.margin = margin(t = 8, r = 8, b = 8, l = 8)
    )
  
  fn <- paste0("OS_forest_LCA_", gsub("[^A-Za-z0-9_-]", "_", cls), ".png")
  ggsave(filename = file.path(output_dir, fn),
         plot = p_cls,
         width = save_width, height = save_height, dpi = save_dpi, units = "in")
  message("Saved forest for LCA ", cls, " -> ", file.path(output_dir, fn))
}

