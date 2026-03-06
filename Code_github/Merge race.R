# 前提：ucec_clinical 与 df 已在环境中
# 目标：把 ucec_clinical$race 合并到 df（基于 submitter_id <-> patient_id）
library(dplyr)
library(stringr)
library(readr)

# --- 1. 检查输入 ---
stopifnot(exists("ucec_clinical"), exists("df"))
cat("Rows: ucec_clinical =", nrow(ucec_clinical), "; df =", nrow(df), "\n")

# --- 2. 规范 ID（取常用的 TCGA patient id 前12位）---
# 注意：TCGA patient barcode 通常是前12字符，如 "TCGA-XX-YYYY"
make_pat12 <- function(x){
  x <- as.character(x)
  x <- str_trim(x)
  # 如果是 longer barcode (e.g. TCGA-XX-YYYY-01A) 仍取前12
  substr(x, 1, 12)
}

ucec_clinical2 <- ucec_clinical %>%
  dplyr::mutate(
    submitter_id_raw = as.character(submitter_id),
    submitter_id_12  = make_pat12(submitter_id_raw),
    race_raw         = if ("race" %in% names(.)) as.character(race) else NA_character_
  ) %>%
  dplyr::select(
    submitter_id_raw,
    submitter_id_12,
    race_raw,
    dplyr::everything()
  )


df2 <- df %>%
  mutate(patient_id_raw = as.character(patient_id),
         patient_id_12 = make_pat12(patient_id_raw))

# --- 3. 若 ucec_clinical 中对同一 submitter 有多条记录，归一处理 ---
# 这里我们保留每个 submitter_id_12 的第一个非 NA race；如果你想用最新的或其它规则可替换
ucec_race_unique <- ucec_clinical2 %>%
  group_by(submitter_id_12) %>%
  summarise(
    race_from_clinical = {
      tmp <- na.omit(race_raw)
      if(length(tmp) == 0) NA_character_ else tmp[1]
    },
    n_records = n(),
    .groups = "drop"
  )

# 报告重复情况
dups <- ucec_race_unique %>% filter(n_records > 1)
if(nrow(dups) > 0){
  message("注意：ucec_clinical 存在 submitter_id_12 重复（按 submitter_id_12 分组后的记录数 >1），示例：")
  print(head(ucec_clinical2 %>% filter(submitter_id_12 %in% head(dups$submitter_id_12,5)) %>% select(submitter_id_raw, submitter_id_12, race_raw)))
}

# --- 4. 左连接（df <- df + race） ---
df_merged <- df2 %>%
  dplyr::left_join(
    ucec_race_unique %>%
      dplyr::select(submitter_id_12, race_from_clinical),
    by = c("patient_id_12" = "submitter_id_12")
  )


# --- 5. 匹配统计与未匹配检查 ---
n_before <- nrow(df)
n_with_race_new <- sum(!is.na(df_merged$race_from_clinical))
n_existing_race_col <- if("race" %in% names(df_merged)) sum(!is.na(df_merged$race)) else NA
message("合并后：从 ucec_clinical 成功带入 race 的样本数 = ", n_with_race_new, " / ", n_before)
if(!is.na(n_existing_race_col)) message("df 中原有非 NA race 数 = ", n_existing_race_col)

# 如果 df 原本已有 race 列，优先保留原有（或用新列覆盖，下面给两种选择）
# 选择 A: 保留原来的 race（若缺则用 clinical 的）
if("race" %in% names(df_merged)){
  df_merged <- df_merged %>%
    mutate(race_final = if_else(!is.na(race), as.character(race), race_from_clinical))
} else {
  df_merged <- df_merged %>%
    mutate(race_final = race_from_clinical)
}

# 报告最终 race_final 的概要
message("race_final: ")
print(table(df_merged$race_final, useNA = "always"))

# --- 6. 输出未匹配样本示例，便于人工核查 ---
unmatched <- df_merged %>% filter(is.na(race_from_clinical)) %>% select(patient_id_raw, patient_id_12) 
write_csv(unmatched, file = "ucec_to_df_unmatched_patient_examples.csv")
message("未从 ucec_clinical 匹配到 race 的样本清单已写出到： ucec_to_df_unmatched_patient_examples.csv （示例首20行）")
print(head(unmatched, 20))

# --- 7. 将结果写回工作区并保存CSV ---
# 将 race_final 放入 df 的标准列名，比如 'race'
df_final <- df_merged %>%
  select(-submitter_id_12, -patient_id_12, -race_from_clinical) %>%
  rename(race_clinical = race_final)  # 或者改为 'race' 覆盖原列

# 如果你希望把最终列名叫 "race"，请改为：
# df_final <- df_final %>% rename(race = race_clinical)

write_csv(df_final, file = "df_with_race_from_ucec_clinical.csv")
message("合并完成，结果已保存为 df_with_race_from_ucec_clinical.csv")




# 将 "High Grade" 替换为 "G3"
df_merged$grade[df_merged$grade == "High Grade"] <- "G3"

# 检查结果
table(df_merged$grade)

write.csv(df_merged, "./tcga_data/df_merged.csv", row.names = FALSE)

library(dplyr)

df_merged <- df_merged %>%
  mutate(stage_group = case_when(
    grepl("Stage I[ABC]?$", stage) ~ "Stage I",
    grepl("Stage II[AB]?$", stage) ~ "Stage II",
    grepl("Stage III", stage)      ~ "Stage III",
    grepl("Stage IV", stage)       ~ "Stage IV",
    TRUE ~ "Unknown" # 处理可能的缺失值
  ))

# 检查合并结果
table(df_merged$stage_group)


library(dplyr)

df_merged <- df_merged %>%
  mutate(histology_group = case_when(
    # 1. Endometrioid (子宫内膜样癌) - 匹配包含 "Endometrioid" 的所有项
    grepl("Endometrioid", histology, ignore.case = TRUE) ~ "Endometrioid",
    
    # 2. Serous (浆液性癌) - 匹配包含 "Serous" 的所有项
    grepl("Serous", histology, ignore.case = TRUE) ~ "Serous",
    
    # 3. Adenocarcinoma_NOS (腺癌，非特指) - 精确匹配
    histology == "Adenocarcinoma, NOS" ~ "Adenocarcinoma_NOS",
    
    # 4. Mixed (混合细胞癌) - 匹配包含 "Mixed" 的项 (你提供的数据中暂无，但建议写上)
    grepl("Mixed", histology, ignore.case = TRUE) ~ "Mixed",
    
    # 5. Other (其他) - 包括透明细胞 (Clear cell)、未分化 (Undifferentiated) 等
    TRUE ~ "Other"
  ))

# 检查归类后的结果
table(df_merged$histology_group)


library(dplyr)

df_merged <- df_merged %>%
  mutate(race_group = case_when(
    # 1. White
    race_final == "white" ~ "White",
    
    # 2. Black
    race_final == "black or african american" ~ "Black",
    
    # 3. 其他所有类型归为 Other (包含 Asian, Native Hawaiian, American Indian 和 Not reported)
    TRUE ~ "Other"
  ))

# 检查转换后的分布
table(df_merged$race_group)

df_merged <- df_merged %>%
  mutate(race_group = case_when(
    # 1. White
    race_final == "white" ~ "White",
    
    # 2. Black
    race_final == "black or african american" ~ "Black",
    
    # 3. 其他所有类型归为 Other (包含 Asian, Native Hawaiian, American Indian 和 Not reported)
    TRUE ~ "Other"
  ))

library(dplyr)

df_merged <- df_merged %>%
  rename(
    stage  = stage_group,
    histol = histology_group,
    race   = race_group
  )

# 检查当前数据框的所有列名
colnames(df_merged)
df_merged <- df_merged %>%
  rename(
    grade  = grade_raw,
  
  )

# 检查当前数据框的所有列名
colnames(df_merged)