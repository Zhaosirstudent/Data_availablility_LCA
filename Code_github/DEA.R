# 0. Environment and Path ------------------------------------------------------------
# BiocManager
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")


cran_pkgs <- c("dplyr", "tidyr", "ggplot2", "pheatmap", "msigdbr", "gridExtra")
bioc_pkgs <- c("TCGAbiolinks", "SummarizedExperiment", "DESeq2", "edgeR", 
               "limma", "clusterProfiler", "GSVA", "maftools")


new_cran <- cran_pkgs[!(cran_pkgs %in% installed.packages()[,"Package"])]
if(length(new_cran)) install.packages(new_cran)


BiocManager::install(bioc_pkgs, update = FALSE, ask = FALSE)


lapply(c(cran_pkgs, bioc_pkgs), library, character.only = TRUE)
# optional
library(maftools)
library(TCGAbiolinks)
library(SummarizedExperiment)
library(DESeq2)
library(edgeR)
library(limma)
library(clusterProfiler)
library(msigdbr)
library(GSVA)
library(pheatmap)
library(dplyr)
library(tidyr)
# optional
library(maftools)

out_dir <- "out_tcga_expression"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
df_out<-df_high_conf
# 1. Prepare patient IDs and LCA grouping -----------------------------------------------
#  df_out loaded into workspace, with column names patient_id and LCA_assigned present.
#  patient-level barcode（First 12 characters）
df_out$patient12 <- substr(df_out$patient_id, 1, 12)


patient_to_LCA <- df_out %>%
  dplyr::select(patient12, LCA_assigned) %>%
  distinct()


table(patient_to_LCA$LCA_assigned)  # quick check


project <- "TCGA-UCEC"   # 若是其它项目请改
query <- GDCquery(
  project = project,
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "HTSeq - Counts"
)

GDCdownload(query)  
se <- GDCprepare(query)   # SummarizedExperiment

# 3. View and filter sample-level information -------------------------------------------
# colData
colData(se)[1:5, c("cases", "sample_type", "barcode")]  # inspect names; 若列名不同用 names(colData(se))

# 通常 colData(se)$barcode 是 sample barcode (e.g. TCGA-AX-A05S-01A-11R-A05S-01)
# 从 sample barcode 获取 patient12：
sample_barcode <- colData(se)$barcode
patient12_from_se <- substr(sample_barcode, 1, 12)

# 只保留 Primary Tumor（sample_type 或 substr 14-15 == "01"）
# Method A: 如果 colData has sample_type:
if("sample_type" %in% colnames(colData(se))) {
  primary_idx <- which(colData(se)$sample_type == "Primary Tumor")
} else {
  # fallback: use barcode characters 14-15
  primary_idx <- which(substr(sample_barcode, 14, 15) == "01")
}
se_tumor <- se[, primary_idx]
sample_barcode_tumor <- colData(se_tumor)$barcode
patient12_tumor <- substr(sample_barcode_tumor, 1, 12)

# 4. Map TCGA expression samples to your patient list -------------------------------

sel_patients <- intersect(unique(df_out$patient12), unique(patient12_tumor))
length(sel_patients)
# Obtain the corresponding sample column index
sel_cols <- which(patient12_tumor %in% sel_patients)
se_sel <- se_tumor[, sel_cols]

# Create a mapping table from sample to patient to LCA.
mapping <- data.frame(
  sample_barcode = colData(se_sel)$barcode,
  patient12 = substr(colData(se_sel)$barcode, 1, 12),
  stringsAsFactors = FALSE
) %>%
  left_join(patient_to_LCA, by = "patient12")


table(mapping$LCA_assigned)

# 5. Extract raw counts and perform quality control and filtering ---------------------------------------
counts <- assay(se_sel)    # check assay names: assay(se_sel)[["HTSeq - Counts"]] in newer versions
dim(counts)                # genes x samples


group <- factor(mapping$LCA_assigned)

dge <- DGEList(counts = counts, genes = rowData(se_sel)$external_gene_name)
keep <- filterByExpr(dge, group = group)
table(keep)
dge <- dge[keep, , keep.lib.sizes=FALSE]
dge <- calcNormFactors(dge)

# 6. Differential expression analysis -----------------------------
design <- model.matrix(~0 + group)   # ~0 + group to get group means
colnames(design) <- levels(group)

v <- voom(dge, design, plot = TRUE)  # optional plot to inspect mean-variance
fit <- lmFit(v, design)


grp <- levels(group)
contrasts <- makeContrasts(
  C2_vs_C1 = Class2 - Class1,
  C3_vs_C1 = Class3 - Class1,
  C3_vs_C2 = Class3 - Class2,
  levels = design
)
fit2 <- contrasts.fit(fit, contrasts)
fit2 <- eBayes(fit2)


top_C2_vs_C1 <- topTable(fit2, coef="C2_vs_C1", n = Inf, sort.by = "P")
write.csv(top_C2_vs_C1, file.path(out_dir, "DE_C2_vs_C1_voom_limma.csv"))
top_C3_vs_C1 <- topTable(fit2, coef="C3_vs_C1", n = Inf)
write.csv(top_C3_vs_C1, file.path(out_dir, "DE_C3_vs_C1_voom_limma.csv"))

# 7.heatmap----------------------------------------------------

sig1 <- top_C2_vs_C1 %>% filter(adj.P.Val < 0.05 & abs(logFC) > 1)
genes_sig <- unique(c(rownames(sig1)[1:50]))  # 取前50（或按显著性）
mat_plot <- v$E[genes_sig, ]  # voom normalized log2 CPM-like values
col_ann <- data.frame(LCA = mapping$LCA_assigned)
rownames(col_ann) <- mapping$sample_barcode

pheatmap(mat_plot, annotation_col = col_ann,
         filename = file.path(out_dir, "heatmap_top_DE_genes.png"),
         show_rownames = TRUE, show_colnames = FALSE, scale = "row")

# 8. Group-average expression (the average expression of each gene within the group) -------------------------------
group_means <- tapply(1:ncol(v$E), mapping$LCA_assigned, function(idx) {
  rowMeans(v$E[, which(mapping$LCA_assigned == idx), drop = FALSE])
})
group_means_mat <- do.call(cbind, group_means)
colnames(group_means_mat) <- names(group_means)
write.csv(group_means_mat, file.path(out_dir, "group_mean_expression_voom.csv"))

# 9. (GSEA/ORA/GSVA) ------------------------------

library(org.Hs.eg.db)

up_genes <- rownames(top_C2_vs_C1 %>% filter(adj.P.Val < 0.05 & logFC > 1))
eg_up <- bitr(up_genes, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")
ego <- enrichGO(eg_up$ENTREZID, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH", readable = TRUE)
write.csv(as.data.frame(ego), file.path(out_dir, "GO_up_C2_vs_C1.csv"))


msig <- msigdbr(species = "Homo sapiens", category = "H")  # hallmark
gs_list <- split(msig$gene_symbol, msig$gs_name)
gsva_res <- gsva(as.matrix(v$E), gs_list, method = "gsva")

fit_gsva <- lmFit(gsva_res, design)
fit_gsva <- contrasts.fit(fit_gsva, contrasts)
fit_gsva <- eBayes(fit_gsva)
top_gsva <- topTable(fit_gsva, coef = "C2_vs_C1", n = Inf)
write.csv(top_gsva, file.path(out_dir, "GSVA_C2_vs_C1.csv"))



write.csv(mapping, file.path(out_dir, "sample_to_patient_to_LCA_map.csv"))
saveRDS(se_sel, file.path(out_dir, "se_selected_tumor_samples.rds"))

message("Done. Results in: ", out_dir)
