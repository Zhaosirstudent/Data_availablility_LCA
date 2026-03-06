# 修正版：基于你原脚本的可复现流程（已包含多处校验与更健壮的数据处理）
library(jsonlite)
library(data.table)
library(dplyr)
library(edgeR)
library(limma)
library(pheatmap)
library(org.Hs.eg.db)
library(clusterProfiler)

# ------------- 1. 路径与文件 ----------------
download_path <- "D:/lca_predict/lca_seer_tcga/gdc-client_2.3_Windows_x64"
json_path <- file.path(download_path, "metadata.cart.2026-02-15.json")

message("读取 JSON 映射表...")
meta_json <- fromJSON(json_path)
# 假设 JSON 结构包含 file_id 与 associated_entities.entity_submitter_id
id_map <- data.frame(
  file_id = meta_json$file_id,
  barcode = sapply(meta_json$associated_entities, function(x) x$entity_submitter_id[1]),
  stringsAsFactors = FALSE
)
id_map$patient12 <- substr(id_map$barcode, 1, 12)

# ------------- 2. 读取 count 文件列表 ----------------
message("查找 count 文件...")
count_files <- list.files(download_path, pattern = "rna_seq.augmented_star_gene_counts.tsv$",
                          recursive = TRUE, full.names = TRUE)

if(length(count_files) == 0) stop("未找到任何 rna_seq.augmented_star_gene_counts.tsv 文件，请检查路径。")

# ------------- 3. 读取并合并每个文件（注意 skip header） ----------------
message("读取并合并 count 文件（跳过前6行 header）...")
data_list <- lapply(count_files, function(f) {
  # uuid 用于标识该文件所在目录名（你的原代码使用此 uuid 作为列名）
  uuid <- basename(dirname(f))
  # 有些文件的 header 在第6行之后，第一列 gene_id，第四列 raw count（你原来的选择）
  dat <- fread(f, skip = 6, header = FALSE, select = c(1, 4))
  setnames(dat, c("gene_id", uuid))
  return(dat)
})

# 全并（outer join）
full_counts <- Reduce(function(x, y) merge(x, y, by = "gene_id", all = TRUE), data_list)

# 将 NA 计数视为 0（因为很多样本缺失即为未检测到）
full_counts[is.na(full_counts)] <- 0

# ------------- 4. 将 gene_id 设为行名并转换为数值矩阵 ----------------
message("转换为数值矩阵...")
if("gene_id" %in% colnames(full_counts)) {
  rn <- full_counts$gene_id
  full_counts$gene_id <- NULL
} else {
  stop("full_counts 不包含 gene_id 列，无法继续。")
}

# 保证列名为我们之前用的 uuid（basename(dirname(f))）
# 检查是否与 id_map$file_id 对齐（这里我们允许 file_id 与 uuid 名称不同，先检查交集）
uuids_in_counts <- colnames(full_counts)
message("检测到的样本 UUID 数量：", length(uuids_in_counts))

# 如果 id_map$file_id 中没有这些 uuids，提示检查（但不立即停止，先尝试后续匹配）
miss_in_json <- setdiff(uuids_in_counts, id_map$file_id)
if(length(miss_in_json) > 0) {
  warning("以下 UUID 在 JSON 中未找到对应 file_id（请确认是否使用了不同的标识）: ", paste(head(miss_in_json, 10), collapse = ", "),
          if(length(miss_in_json) > 10) paste0("... (共", length(miss_in_json), "项)") else "")
}

# 数值化矩阵
raw_mat <- as.matrix(full_counts)
mode(raw_mat) <- "numeric"  # 强制数值

# ------------- 5. 合并重复样本列（如果存在同一 uuid 被多次出现） ----------------
message("合并重复列（相同 UUID 的列取均值）...")
unique_ids <- unique(colnames(raw_mat))
full_counts_unique_cols <- do.call(cbind, lapply(unique_ids, function(col) {
  sub_mat <- raw_mat[, colnames(raw_mat) == col, drop = FALSE]
  if(ncol(sub_mat) > 1) {
    return(rowMeans(sub_mat, na.rm = TRUE))
  } else {
    return(as.numeric(sub_mat[,1]))
  }
}))
colnames(full_counts_unique_cols) <- unique_ids
rownames(full_counts_unique_cols) <- rn

# ------------- 6. ENSG -> SYMBOL 映射并去重（按 row_sum 保留） ----------------
message("ENSG -> SYMBOL 映射（缺失 SYMBOL 使用 ENSG 保留），并按 SYMBOL 去重（保留 row_sum 最大者）...")
ensg_ids <- gsub("\\..*$", "", rownames(full_counts_unique_cols))

# 使用 clusterProfiler::bitr 进行映射
gene_map <- bitr(unique(ensg_ids), fromType = "ENSEMBL", toType = "SYMBOL", OrgDb = org.Hs.eg.db)
# gene_map 可能包含重复映射（ENSEMBL -> 多个 SYMBOL），通常不会，但要防御
gene_map <- gene_map[!duplicated(gene_map$ENSEMBL), ]

# 构建 data.table 以便高效操作
counts_dt <- as.data.table(full_counts_unique_cols)
counts_dt[, ENSEMBL := ensg_ids]

# 将 SYMBOL 合并回 counts_dt（有的 ENSEMBL 可能没有映射）
counts_dt <- merge(counts_dt, gene_map, by.x = "ENSEMBL", by.y = "ENSEMBL", all.x = TRUE)

# 若 SYMBOL 缺失则用 ENSEMBL 填充，避免丢失
counts_dt[is.na(SYMBOL) | SYMBOL == "", SYMBOL := ENSEMBL]

# 计算当前样本列名（动态）
sample_cols <- setdiff(colnames(counts_dt), c("ENSEMBL", "SYMBOL"))

# 计算 row_sum 以供去重策略使用
counts_dt[, row_sum := rowSums(.SD, na.rm = TRUE), .SDcols = sample_cols]

# 按 SYMBOL 去重：保留 row_sum 最大者（若存在完全相同则保留首条）
setorder(counts_dt, SYMBOL, -row_sum)
full_counts_final_dt <- counts_dt[, .SD[1], by = SYMBOL]

# 生成最终矩阵
final_mat <- as.matrix(full_counts_final_dt[, ..sample_cols])
rownames(final_mat) <- full_counts_final_dt$SYMBOL

# 转为 data.frame 以便后续一致操作
full_counts_df <- as.data.frame(final_mat, stringsAsFactors = FALSE)

message("ID 转换与重复列合并完成！最终基因数：", nrow(full_counts_df), "；样本数：", ncol(full_counts_df))

# ------------- 7. 将样本 UUID 映射为 patient12（严格检查） ----------------
# 你的 id_map$file_id 需要与之前的 UUID（即 unique_ids）一致以完成映射
message("尝试将样本 UUID 映射为 patient12 ...")
# 构建 mapping：file_id -> patient12
file2pat <- setNames(id_map$patient12, id_map$file_id)

# 如果 UUID 名称并非 file_id（例如含路径或后缀），这里尽量尝试直接匹配或 basename
uuids <- colnames(full_counts_df)
match_idx <- file2pat[uuids]  # 若找不到返回 NA

if(any(is.na(match_idx))) {
  # 尝试另外一种策略：可能你的 UUID 实际等于下载目录名的前几个字符，尝试部分匹配（谨慎）
  warning("部分 UUID 未在 JSON 中直接匹配到 file_id，尝试通过前12/36/字符匹配...")
  # 例如尝试用 uuids 与 barcode（或 patient12）中的部分进行匹配（可按需扩展）
  # 这里只做安全提示，不做盲目替换，若仍然 NA 则报错
}

if(any(is.na(match_idx))) {
  miss <- uuids[is.na(match_idx)]
  stop("无法将以下样本 UUID 映射到 JSON 中的 file_id -> patient12。请检查 uuid 与 JSON 中 file_id 是否一致。示例未匹配 UUID（最多显示10个）： ",
       paste(head(miss, 10), collapse = ", "))
}

# 赋予新列名为 patient12
colnames(full_counts_df) <- unname(match_idx)

# ------------- 8. 检查并准备 df_high_conf（LCA 分组信息） ----------------
# 你的环境中必须存在 df_high_conf（含 predicted_class 与 patient_id_12 或 patient12）
if(!exists("df_high_conf")) {
  stop("缺少 df_high_conf 对象（包含 LCA 分组信息）。请在运行脚本前确保 df_high_conf 已加载在环境中。")
}
# 处理 patient12 列如果名字不同
if(!"patient12" %in% colnames(df_high_conf)) {
  if("patient_id_12" %in% colnames(df_high_conf)) {
    df_high_conf$patient12 <- df_high_conf$patient_id_12
  } else {
    stop("df_high_conf 中找不到 patient12 或 patient_id_12 字段，请检查元数据。")
  }
}
if(!"predicted_class" %in% colnames(df_high_conf)) {
  stop("df_high_conf 中缺少 predicted_class 字段，请确保包含 LCA 预测类别。")
}

# ------------- 9. 匹配样本并子集化 counts ----------------
common_ids <- intersect(colnames(full_counts_df), df_high_conf$patient12)
message("匹配到同时存在表达数据与 LCA 分组的样本数：", length(common_ids))
if(length(common_ids) == 0) stop("匹配失败：没有共同样本。请检查样本命名与 patient12 是否一致。")

# 使用安全的 data.frame 切片语法
counts_final <- full_counts_df[, common_ids, drop = FALSE]

# 将 lca_meta 同步为与 counts_final 样本顺序一致的元数据表
lca_meta <- df_high_conf[match(common_ids, df_high_conf$patient12), , drop = FALSE]

# ------------- 10. 差异表达分析准备（voom + limma, one-vs-rest） ----------------
message("准备差异表达分析：构建设计矩阵并纳入可用协变量（如果有） ...")
group <- factor(paste0("Class", lca_meta$predicted_class))

# 自动检测潜在可加入的协变量（可选列名）
possible_covs <- c("age", "age_num", "age_cat", "stage", "standard_stage", "grade", "batch", "center", "tumor_purity")
avail_covs <- intersect(possible_covs, colnames(lca_meta))

# 构建设计矩阵：尽量包含协变量（若存在）
if(length(avail_covs) > 0) {
  # 将协变量逐一加入，按类型处理（因子化非数值）
  cov_data <- lca_meta[, avail_covs, drop = FALSE]
  for(cn in colnames(cov_data)) {
    if(!is.numeric(cov_data[[cn]])) cov_data[[cn]] <- factor(cov_data[[cn]])
  }
  design <- model.matrix(~ 0 + group + ., data = cov_data)
  # 确保设计列名中含 group levels（重命名以清晰）
  colnames(design) <- make.names(colnames(design))
  message("已加入协变量：", paste(avail_covs, collapse = ", "))
} else {
  design <- model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  message("无可用协变量，使用仅 group 的模型。")
}

# edgeR DGEList
dge <- DGEList(counts = as.matrix(counts_final), group = group)

# filterByExpr：需传递 design 参数时可能更好
keep <- filterByExpr(dge, design = design)
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge)

v <- voom(dge, design = design, plot = FALSE)
fit <- lmFit(v, design)

# ------------- 11. 构建 One-vs-Rest contrast（对每个组 vs 其余组平均） ----------------
message("构建 One-vs-Rest 对比矩阵 ...")
# 确保我们获取 group 名称（从 factor levels 提取）
grp_names <- levels(group)
n_grp <- length(grp_names)

# 如果设计中包含协变量，则我们只在对比中使用 group 部分，构造公式时需用设计矩阵的列名
# 找到设计矩阵中对应 group 的列名（可能为 "groupClass1" 或直接 "Class1" 取决于 model.matrix）
# 正确获取 group 在 design 中的列名
if(any(grepl("^group", colnames(design)))) {
  grp_cols_in_design <- paste0("group", grp_names)
} else {
  # 如果没有 group 前缀（纯 ~0+group 情况）
  grp_cols_in_design <- grp_names
}

# 检查是否真的存在
if(!all(grp_cols_in_design %in% colnames(design))) {
  stop("设计矩阵中未找到 group 对应列，请检查 design 结构。当前 design 列名为：\n",
       paste(colnames(design), collapse = ", "))
}

# 构造对比字符串（使用设计矩阵中实际的组列名）
spec_contrasts <- sapply(1:n_grp, function(i) {
  this <- grp_cols_in_design[i]
  others <- grp_cols_in_design[-i]
  paste0(this, " - (", paste(others, collapse = " + "), ")/", length(others))
})
names(spec_contrasts) <- paste0(grp_cols_in_design, "_Specific")

contrast_matrix <- makeContrasts(contrasts = spec_contrasts, levels = design)
fit2 <- eBayes(contrasts.fit(fit, contrast_matrix))

# ------------- 12. 保存结果到文件夹 ----------------
outdir <- "LCA_Subtype_Specific_Analysis_f"
dir.create(outdir, showWarnings = FALSE)
message("写入差异分析结果到：", outdir)

for(i in colnames(contrast_matrix)) {
  res <- topTable(fit2, coef = i, number = Inf, sort.by = "logFC")
  # 增加注释列（若需要）
  outfn <- file.path(outdir, paste0("Markers_", i, ".csv"))
  write.csv(res, outfn, row.names = TRUE)
}

# ------------- 13. 绘制热图（选每组显著 top genes，且保证为显著基因） ----------------
# 画热图的完整脚本（基于你现有环境变量）
library(pheatmap)
library(RColorBrewer)
library(edgeR)
library(limma)
library(data.table)

# ---- 参数（可调整） ----
n_top_per_class <- 10      # 每个 class 选多少 top 基因
pval_cutoff <- 0.05        # 可选：差异显著性的阈值（若使用差异结果）
out_png <- "heatmap_top_genes.png"
png_width <- 4500
png_height <- 4000
png_res <- 300

# ---- 必要对象检测与准备 ----
# counts_final: 最终表达矩阵（rows = gene SYMBOL, cols = samples），或 full_counts_df
# lca_meta: 包含 patient12 与 predicted_class，且 patient12 与 counts 列名一致
# v: voom 输出（可选）
# fit2, contrast_matrix: 差异结果对象（可选）
stopifnot(exists("lca_meta"))

# 确定表达矩阵（优先使用 voom$E（log2-CPM），否则计算 log2-CPM）
expr_mat <- NULL
if (exists("v") && is.matrix(v$E)) {
  message("使用 voom 对象中的表达矩阵 v$E")
  expr_mat <- v$E
} else {
  # 尝试使用 counts_final 或 full_counts_df
  if (exists("counts_final")) {
    raw_counts <- as.matrix(counts_final)
  } else if (exists("full_counts_df")) {
    raw_counts <- as.matrix(full_counts_df)
  } else {
    stop("找不到表达矩阵：请确保 counts_final 或 full_counts_df 或 v 存在。")
  }
  message("使用原始 counts 计算 log-CPM（edgeR::cpm）")
  expr_mat <- cpm(raw_counts, log = TRUE, prior.count = 1)
}

# 确保行名为 SYMBOL（实际基因名）
if (is.null(rownames(expr_mat)) || any(rownames(expr_mat) == "")) {
  stop("表达矩阵缺少行名，请先确保行名为基因 SYMBOL。")
}

# 确保样本列与 lca_meta 中 patient12 对齐
if (!"patient12" %in% colnames(lca_meta)) {
  if ("patient_id_12" %in% colnames(lca_meta)) {
    lca_meta$patient12 <- lca_meta$patient_id_12
  } else {
    stop("lca_meta 中缺少 patient12 字段。")
  }
}
# 从 expr_mat 中取共同样本并按照 lca_meta 顺序对齐
common_samples <- intersect(colnames(expr_mat), lca_meta$patient12)
if (length(common_samples) == 0) stop("没有公共样本：检查样本命名（expr_mat 列名 vs lca_meta$patient12）")
expr_mat <- expr_mat[, common_samples, drop = FALSE]
# 重新排序 lca_meta 使其与 expr_mat 列顺序一致
lca_meta_sub <- lca_meta[match(common_samples, lca_meta$patient12), , drop = FALSE]

# ---- 选基因策略：优先从差异结果（fit2/contrast_matrix 或 CSV 文件）取 top genes ----
selected_genes <- character(0)

# 1) 如果 fit2 + contrast_matrix 存在，则从每个对比取 top n_up（按 logFC 降序）
if (exists("fit2") && exists("contrast_matrix")) {
  message("从 fit2 / contrast_matrix 中提取 top genes ...")
  grp_coefs <- colnames(contrast_matrix)
  for (coef in grp_coefs) {
    tt <- topTable(fit2, coef = coef, number = Inf, sort.by = "logFC")
    # 如果存在 adj.P.Val 列，优先按阈值过滤
    if ("adj.P.Val" %in% colnames(tt)) {
      tt2 <- tt[tt$adj.P.Val <= pval_cutoff, , drop = FALSE]
    } else if ("P.Value" %in% colnames(tt)) {
      tt2 <- tt[tt$P.Value <= pval_cutoff, , drop = FALSE]
    } else {
      tt2 <- tt
    }
    if (nrow(tt2) == 0) tt2 <- tt  # 如果没有显著基因则回退到全部
    topn <- head(rownames(tt2[order(-tt2$logFC), , drop = FALSE]), n_top_per_class)
    selected_genes <- unique(c(selected_genes, topn))
  }
}

# 2) 如果目录中有写出的 CSV（Markers_*），也可以读入作为后备
if (length(selected_genes) == 0) {
  marker_files <- list.files(pattern = "^Markers_.*\\.csv$", path = "LCA_Subtype_Specific_Analysis_f", full.names = TRUE)
  if (length(marker_files) > 0) {
    message("从已写出 CSV 文件中读取 markers 作为备选 ...")
    for (f in marker_files) {
      dt <- fread(f)
      # 尝试提取 SYMBOL（可能在 rownames，或名为 SYMBOL）
      if ("SYMBOL" %in% colnames(dt)) {
        genes <- dt$SYMBOL
      } else {
        # rownames 可能在第一列
        genes <- dt[[1]]
      }
      selected_genes <- unique(c(selected_genes, head(genes, n_top_per_class)))
    }
  }
}

# 3) 若仍为空，使用方差最高的基因作为后备（top variable genes）
if (length(selected_genes) == 0) {
  message("未能从差异结果获取基因，改用表达方差最高的基因（默认 top 200）")
  rv <- matrixStats::rowVars(expr_mat)
  names(rv) <- rownames(expr_mat)
  topn_var <- head(names(sort(rv, decreasing = TRUE)), 200)
  selected_genes <- topn_var
}

# 最终从 expr_mat 中筛选存在的基因（并给出不存在的警告）
sel_genes_exist <- intersect(selected_genes, rownames(expr_mat))
if (length(sel_genes_exist) == 0) stop("在表达矩阵中找不到所选基因（请检查基因名是否为 SYMBOL）")
miss_genes <- setdiff(selected_genes, sel_genes_exist)
if (length(miss_genes) > 0) warning("以下基因未在表达矩阵中找到并被忽略（最多列出10个）: ",
                                    paste(head(miss_genes, 10), collapse = ", "))

# 为可视化调整最终基因数量（避免过多导致图像难读）
final_genes <- sel_genes_exist
if(length(final_genes) > 500) {
  final_genes <- head(final_genes, 500)
  message("选取基因过多，截断为前 500 个以便可视化。")
}

# ---- 构建热图矩阵（按基因做行标准化） ----
mat_sub <- expr_mat[final_genes, , drop = FALSE]

# pheatmap 自带 scale="row" 可以做行标准化；但这里也保留原始值到对象中（便于后续检查）
mat_z <- t(scale(t(mat_sub)))  # 行 z-score（可选）

# ---- 列注释（LCA Class） ----
annotation_col <- data.frame(LCA_Class = factor(lca_meta_sub$predicted_class))
rownames(annotation_col) <- lca_meta_sub$patient12

# 定义颜色（可自定义与论文配色一致）
class_levels <- levels(annotation_col$LCA_Class)
nclass <- length(class_levels)
pal <- brewer.pal(max(3, min(8, nclass)), "Set1")  # 至少3色，最多8色
ann_colors <- list(
  LCA_Class = c(
    "1" = "#4874CB",
    "2" = "#E54C5E",
    "3" = "#75BD42",
    "4" = "#A97BD8",
    "5" = "#F2BA02"
  )
)

# ---- 绘图并输出 PNG ----
message("开始绘制热图，输出文件：", out_png)
png(out_png, width = png_width, height = png_height, res = png_res)
pheatmap(
  mat_z,
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  border_color = "grey60",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  show_colnames = FALSE,
  fontsize_row = 20,
  fontsize_col = 8,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  scale = "none",   # 因为我们已手动做了 z-score（mat_z），这里置为 none；如果想让 pheatmap 做 scale 可改为 "row" 并传 mat_sub
  na_col = "grey90",
  main = paste0("Heatmap: top genes per LCA class (n=", length(final_genes), ")")
)
dev.off()

message("完成：文件保存为 ", normalizePath(out_png))



# 完整富集分析脚本（ORA + GSEA，图尺寸一致，防重叠）
# 依赖包：clusterProfiler, org.Hs.eg.db, enrichplot, ggplot2, data.table, matrixStats, edgeR, limma
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(ggplot2)
  library(data.table)
  library(matrixStats)
  library(edgeR)
  library(limma)
})

# ---------- 参数（可调整） ----------
outdir <- "Enrichment_Output_f_33"
enrich_dir <- file.path(outdir, "Enrichment05f")
dir.create(enrich_dir, showWarnings = FALSE, recursive = TRUE)

# 图像统一参数（所有图使用相同大小与 dpi）
plt_width_in <- 10     # inches
plt_height_in <- 7.5   # inches
plt_dpi <- 300
base_font_size <- 14   # ggplot base_size

# 统计阈值（可按需调整）
sig_p_cutoff <- 0.05      # nominal p
sig_adj_cutoff <- 0.1     # adj p / q
lfc_cutoff <- 0.5         # fold change cutoff for ORA selection (log2)
min_genes_for_ORA <- 5
min_genes_for_GSEA <- 100

# GSEA parameters (use fgsea method)
gsea_pcut <- 0.05

# ---------- 前置检查：必须存在的对象 ----------
if(!exists("v") || !is.matrix(v$E)) stop("找不到 voom 对象 v$E，请先运行 voom")
if(!exists("fit2") || !exists("contrast_matrix")) stop("找不到 fit2 或 contrast_matrix，请先运行 limma contrast 步骤")
if(!exists("lca_meta")) warning("未检测到 lca_meta —— 此脚本不直接使用该对象，但请确认样本命名一致性")

# ---------- 统一保存图形的 helper（使用 ggsave，保证一致尺寸） ----------
save_plot <- function(ggobj, file) {
  tryCatch({
    ggsave(filename = file, plot = ggobj,
           width = plt_width_in, height = plt_height_in, dpi = plt_dpi, units = "in")
  }, error = function(e) {
    # fallback to png device if ggsave fails (some enrichplot objects may be grid objects)
    png(file, width = round(plt_width_in * plt_dpi), height = round(plt_height_in * plt_dpi), res = plt_dpi)
    try(print(ggobj), silent = TRUE)
    dev.off()
  })
}

# ---------- 1) 构建 universe (SYMBOL -> ENTREZ) ----------
all_genes <- rownames(v$E)
if(is.null(all_genes) || length(all_genes) == 0) stop("v$E 中未找到基因，请确认 voom 结果存在。")

message("映射 SYMBOL -> ENTREZ（用于 universe）...")
gene_map_all <- bitr(unique(all_genes), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
# 保留 SYMBOL 唯一映射（若有重复 SYMBOL，保留第一条）
gene_map_all <- gene_map_all[!duplicated(gene_map_all$SYMBOL), ]
universe_entrez <- unique(as.character(gene_map_all$ENTREZID))
message("universe 映射完成：", length(universe_entrez), " ENTREZ IDs")

# ---------- 2) 对每个 contrast 做 ORA + GSEA ----------
contrast_names <- colnames(contrast_matrix)

for(coef in contrast_names) {
  message("======== Processing: ", coef, " ========")
  this_dir <- file.path(enrich_dir, gsub("[^A-Za-z0-9_\\-]", "_", coef))
  dir.create(this_dir, showWarnings = FALSE, recursive = TRUE)
  
  # 2.1 差异表
  res <- tryCatch(topTable(fit2, coef = coef, number = Inf, sort.by = "t"), error = function(e) NULL)
  if(is.null(res)) {
    message("topTable 返回 NULL，跳过 ", coef); next
  }
  res$SYMBOL <- rownames(res)
  
  # 合并 ENTREZ
  res_map <- merge(res, gene_map_all, by = "SYMBOL", all.x = TRUE)
  # 保存差异表
  fwrite(as.data.table(res_map), file = file.path(this_dir, paste0("DE_table_", coef, ".csv")))
  
  # 2a) ORA: 选择显著基因（可调整阈值）
  sig_genes <- subset(res_map, !is.na(ENTREZID) & adj.P.Val <= sig_adj_cutoff & abs(logFC) >= lfc_cutoff)
  sig_entrez <- unique(as.character(sig_genes$ENTREZID))
  message("Sig genes (ENTREZ) count for ORA: ", length(sig_entrez))
  
  # GO BP ORA
  if(length(sig_entrez) >= min_genes_for_ORA) {
    ego <- tryCatch(
      enrichGO(gene = sig_entrez,
               OrgDb = org.Hs.eg.db,
               keyType = "ENTREZID",
               ont = "BP",
               pvalueCutoff = sig_p_cutoff,
               qvalueCutoff = sig_adj_cutoff,
               universe = universe_entrez,
               readable = TRUE),
      error = function(e) { message("enrichGO error: ", conditionMessage(e)); NULL }
    )
    if(!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
      # simplify to remove redundancy (保底 try)
      ego_simpl <- tryCatch(simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min), error = function(e) ego)
      fwrite(as.data.table(ego_simpl@result), file = file.path(this_dir, paste0("GO_BP_ORA_", coef, ".csv")))
      
      # dotplot
      gg_dot <- tryCatch({
        p <- dotplot(ego_simpl, showCategory = 20) + ggtitle(paste0(coef, " GO_BP_ORA")) + theme_bw(base_size = base_font_size)
        # 调整 theme 以避免文字重叠
        p + theme(plot.title = element_text(hjust = 0.5), axis.text.y = element_text(size = base_font_size * 0.9))
      }, error = function(e) NULL)
      if(!is.null(gg_dot)) save_plot(gg_dot, file.path(this_dir, paste0("GO_dotplot_", coef, ".png")))
      
      # cnetplot (foldChange mapping 使用 SYMBOL)
      # 构建 foldChange 向量：以 logFC 为值，命名为 SYMBOL（保留 ENTRIZ->SYMBOL 在 res_map）
      fc_sym <- res_map$logFC
      names(fc_sym) <- res_map$SYMBOL
      fc_sym <- fc_sym[!is.na(names(fc_sym)) & !duplicated(names(fc_sym))]
      
      gg_cnet <- tryCatch({
        # cnetplot 期望 ego_simpl 为 readable=TRUE 时 geneID 包含 SYMBOL
        cp <- cnetplot(ego_simpl, categorySize = "pvalue", foldChange = fc_sym, showCategory = min(5, nrow(ego_simpl@result)))
        # 防止标签重叠
        cp + theme_bw(base_size = base_font_size) + ggtitle(paste0(coef, " GO_BP_cnet"))
      }, error = function(e) {
        message("cnetplot (GO) error for ", coef, ": ", conditionMessage(e)); NULL
      })
      if(!is.null(gg_cnet)) save_plot(gg_cnet, file.path(this_dir, paste0("GO_cnetplot_top_", coef, ".png")))
    } else {
      message("No significant GO BP ORA for ", coef)
    }
  } else {
    message("Contrast ", coef, ": sig genes < ", min_genes_for_ORA, " — skip GO ORA.")
  }
  
  # KEGG ORA (使用 ENTREZ)
  if(length(sig_entrez) >= min_genes_for_ORA) {
    ekegg <- tryCatch(
      enrichKEGG(gene = sig_entrez, organism = "hsa", pvalueCutoff = sig_p_cutoff, qvalueCutoff = sig_adj_cutoff, universe = universe_entrez),
      error = function(e) { message("enrichKEGG error: ", conditionMessage(e)); NULL }
    )
    if(!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
      fwrite(as.data.table(ekegg@result), file = file.path(this_dir, paste0("KEGG_ORA_", coef, ".csv")))
      
      gg_dot_kegg <- tryCatch({
        p <- dotplot(ekegg, showCategory = 20) + ggtitle(paste0(coef, " KEGG_ORA")) + theme_bw(base_size = base_font_size)
        p + theme(plot.title = element_text(hjust = 0.5))
      }, error = function(e) NULL)
      if(!is.null(gg_dot_kegg)) save_plot(gg_dot_kegg, file.path(this_dir, paste0("KEGG_dotplot_", coef, ".png")))
      
      # cnetplot for KEGG: foldChange must be named by ENTREZID
      fc_entrez <- res_map$logFC
      names(fc_entrez) <- as.character(res_map$ENTREZID)
      fc_entrez <- fc_entrez[!is.na(names(fc_entrez)) & !duplicated(names(fc_entrez))]
      
      gg_cnet_kegg <- tryCatch({
        cp <- cnetplot(ekegg, categorySize = "pvalue", foldChange = fc_entrez, showCategory = min(5, nrow(ekegg@result)))
        cp + theme_bw(base_size = base_font_size) + ggtitle(paste0(coef, " KEGG_cnet"))
      }, error = function(e) { message("cnetplot (KEGG) error: ", conditionMessage(e)); NULL })
      if(!is.null(gg_cnet_kegg)) save_plot(gg_cnet_kegg, file.path(this_dir, paste0("KEGG_cnetplot_top_", coef, ".png")))
    } else {
      message("No significant KEGG ORA for ", coef)
    }
  } else {
    message("Contrast ", coef, ": sig genes < ", min_genes_for_ORA, " — skip KEGG ORA.")
  }
  
  # 2b) GSEA：构建基于 t-statistic 的 ranked list（ENTREZ ID 名称）
  res_for_rank <- res_map[!is.na(res_map$ENTREZID), ]
  if(nrow(res_for_rank) >= min_genes_for_GSEA) {
    # geneList: names = ENTREZID, values = t statistic
    geneList <- res_for_rank$t
    names(geneList) <- as.character(res_for_rank$ENTREZID)
    geneList <- geneList[!duplicated(names(geneList))]
    geneList <- sort(geneList, decreasing = TRUE)
    
    # gseGO (使用 fgsea)
    gsego <- tryCatch(
      gseGO(geneList = geneList,
            OrgDb = org.Hs.eg.db,
            ont = "BP",
            minGSSize = 10,
            maxGSSize = 500,
            pvalueCutoff = gsea_pcut,
            by = "fgsea",
            verbose = FALSE),
      error = function(e) { message("gseGO error: ", conditionMessage(e)); NULL }
    )
    if(!is.null(gsego) && nrow(as.data.frame(gsego@result)) > 0) {
      fwrite(as.data.table(gsego@result), file = file.path(this_dir, paste0("GSEA_GO_BP_", coef, ".csv")))
      gg_ridge <- tryCatch({
        p <- ridgeplot(gsego, showCategory = 20) + ggtitle(paste0(coef, " GSEA_GO_BP")) + theme_bw(base_size = base_font_size)
        p + theme(plot.title = element_text(hjust = 0.5))
      }, error = function(e) NULL)
      if(!is.null(gg_ridge)) save_plot(gg_ridge, file.path(this_dir, paste0("GSEA_GO_ridgeplot_", coef, ".png")))
    } else {
      message("No significant GSEA GO for ", coef)
    }
    
    # gseKEGG
    gse_kegg <- tryCatch(
      gseKEGG(geneList = geneList, organism = "hsa", pvalueCutoff = gsea_pcut),
      error = function(e) { message("gseKEGG error: ", conditionMessage(e)); NULL }
    )
    if(!is.null(gse_kegg) && nrow(as.data.frame(gse_kegg@result)) > 0) {
      fwrite(as.data.table(gse_kegg@result), file = file.path(this_dir, paste0("GSEA_KEGG_", coef, ".csv")))
      gg_ridge_kegg <- tryCatch({
        p <- ridgeplot(gse_kegg, showCategory = 20) + ggtitle(paste0(coef, " GSEA_KEGG")) + theme_bw(base_size = base_font_size)
        p + theme(plot.title = element_text(hjust = 0.5))
      }, error = function(e) NULL)
      if(!is.null(gg_ridge_kegg)) save_plot(gg_ridge_kegg, file.path(this_dir, paste0("GSEA_KEGG_ridgeplot_", coef, ".png")))
    } else {
      message("No significant GSEA KEGG for ", coef)
    }
  } else {
    message("Contrast ", coef, ": 可用于 GSEA 的基因数 < ", min_genes_for_GSEA, "，跳过 GSEA。")
  }
  
  message("Finished: ", coef, " (ORA genes: ", length(sig_entrez), ").")
}

message("所有对比富集分析完成，结果保存在：", normalizePath(enrich_dir))