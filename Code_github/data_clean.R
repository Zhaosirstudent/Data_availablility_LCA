#project lca
#install.packages("data.table")
library(data.table)

# 读取文件 (自动检测分隔符)
raw_data <- fread("export.txt")

# 查看前几行
head(raw_data)

# 使用阿里云镜像重试
#install.packages("skimr", repos = "https://mirrors.aliyun.com/CRAN/")
library(skimr)

# 假设你的数据叫 seer_data
skim(raw_data)


colnames(raw_data) <- c("Age recode with <1 year olds and 90+", "Sex", "Year of diagnosis", "PRCDA 2020", "Race recode (W, B, AI, API)", "Origin recode NHIA (Hispanic, Non-Hisp)", "Race and origin recode (NHW, NHB, NHAIAN, NHAPI, Hispanic)", "Primary Site - labeled", "Behavior code ICD-O-3", "Site recode ICD-O-3/WHO 2008", "TNM 7/CS v0204+ Schema (thru 2017)", "TNM 7/CS v0204+ Schema recode", "AYA site recode 2020 Revision", "Lymphoid neoplasm recode 2021 Revision", "ICCC site recode 3rd edition/IARC 2017", "SEER Brain and CNS Recode", "Site recode ICD-O-3 2023 Revision", "Site recode ICD-O-3 2023 Revision Expanded", "CS Schema - AJCC 6th Edition", "Primary Site", "Histologic Type ICD-O-3", "Behavior recode for analysis",
                        "Grade Recode (thru 2017)", "Derived Summary Grade 2018 (2018+)", "Grade Clinical (2018+)", "Grade Pathological (2018+)", "Laterality", "Diagnostic Confirmation", "ICD-O-3 Hist/behav", "ICD-O-3 Hist/behav, malignant", "Histology recode - broad groupings", "ICCC site recode extended 3rd edition/IARC 2017", "Site recode ICD-O-3/WHO 2008 (for SIRs)", "Schema ID (2018+)", "AJCC ID (2018+)", "EOD Schema ID Recode (2010+)", "Site recode - rare tumors",
                        "Combined Summary Stage with Expanded Regional Codes (2004+)",
                        "Derived EOD 2018 T Recode (2018+)", "Derived EOD 2018 N Recode (2018+)", "Derived EOD 2018 M Recode (2018+)", "Derived EOD 2018 Stage Group Recode (2018+)", "Derived AJCC Stage Group, 7th ed (2010-2015)", "Derived AJCC T, 7th ed (2010-2015)", "Derived AJCC N, 7th ed (2010-2015)", "Derived AJCC M, 7th ed (2010-2015)", "7th Edition Stage Group Recode (2016-2017)", "Derived SEER Combined T (2016-2017)", "Derived SEER Combined N (2016-2017)", "Derived SEER Combined M (2016-2017)", 
                        "RX Summ--Surg Prim Site (1998+)", "RX Summ--Scope Reg LN Sur (2003+)", "RX Summ--Surg Oth Reg/Dis (2003+)", "RX Summ--Surg/Rad Seq", "Chemotherapy recode (yes, no/unk)", "RX Summ--Systemic/Sur Seq (2007+)", "Time from diagnosis to treatment in days recode", "Tumor Size Over Time Recode (1988+)", "COD to site recode", "SEER cause-specific death classification", "SEER other cause of death classification", "Survival months", "Survival months flag", "COD to site rec KM", "COD to site recode ICD-O-3 2023 Revision", "COD to site recode ICD-O-3 2023 Revision Expanded (1999+)", "Vital status recode (study cutoff used)", "Patient ID", "Type of Reporting Source", "Marital status at diagnosis", "CoC Accredited Flag (2018+)", "Median household income inflation adj to 2023", "Rural-Urban Continuum Code")
saveRDS(raw_data, file = "raw_data.rds")
# 下次读取：data <- readRDS("cleaned_seer_data.rds")
raw_data[raw_data == "Blank(s)"] <- NA

library(dplyr)

# 1. 首先处理掉各种“无效值”，统一为 NA
final_df <- raw_data %>%
  mutate(across(starts_with("Derived") | starts_with("7th"), 
                ~na_if(., "Blank(s)"))) %>%
  mutate(across(starts_with("Derived") | starts_with("7th"), 
                ~na_if(., "Unknown")))

# 2. 执行分期整合
final_df <- final_df %>%
  mutate(
    # --- 整合 Stage Group (总分期) ---
    combined_stage = case_when(
      !is.na(`Derived AJCC Stage Group, 7th ed (2010-2015)`) ~ `Derived AJCC Stage Group, 7th ed (2010-2015)`,
      !is.na(`7th Edition Stage Group Recode (2016-2017)`)  ~ `7th Edition Stage Group Recode (2016-2017)`,
      !is.na(`Derived EOD 2018 Stage Group Recode (2018+)`) ~ `Derived EOD 2018 Stage Group Recode (2018+)`,
      TRUE ~ NA_character_
    ),
    
    # --- 整合 T 分期 ---
    combined_t = case_when(
      !is.na(`Derived AJCC T, 7th ed (2010-2015)`) ~ `Derived AJCC T, 7th ed (2010-2015)`,
      !is.na(`Derived SEER Combined T (2016-2017)`) ~ `Derived SEER Combined T (2016-2017)`,
      !is.na(`Derived EOD 2018 T Recode (2018+)`)   ~ `Derived EOD 2018 T Recode (2018+)`,
      TRUE ~ NA_character_
    ),
    
    # --- 整合 N 分期 ---
    combined_n = case_when(
      !is.na(`Derived AJCC N, 7th ed (2010-2015)`) ~ `Derived AJCC N, 7th ed (2010-2015)`,
      !is.na(`Derived SEER Combined N (2016-2017)`) ~ `Derived SEER Combined N (2016-2017)`,
      !is.na(`Derived EOD 2018 N Recode (2018+)`)   ~ `Derived EOD 2018 N Recode (2018+)`,
      TRUE ~ NA_character_
    ),
    # --- 整合 M 分期 (远处转移) ---
    combined_m = case_when(
      !is.na(`Derived AJCC M, 7th ed (2010-2015)`) ~ `Derived AJCC M, 7th ed (2010-2015)`,
      !is.na(`Derived SEER Combined M (2016-2017)`) ~ `Derived SEER Combined M (2016-2017)`,
      !is.na(`Derived EOD 2018 M Recode (2018+)`)   ~ `Derived EOD 2018 M Recode (2018+)`,
      TRUE ~ "M_Unknown"
    )
  )
library(dplyr)

final_df <- final_df %>%
  mutate(
    # --- 统一 T 分期 ---
    T_stage = case_when(
      grepl("1A", combined_t, ignore.case = TRUE) ~ "T1a",
      grepl("1B", combined_t, ignore.case = TRUE) ~ "T1b",
      grepl("1",  combined_t) & !grepl("1A|1B", combined_t) ~ "T1", # 处理 T1NOS 或 p1
      grepl("2",  combined_t) ~ "T2",
      grepl("3",  combined_t) ~ "T3",
      grepl("4",  combined_t) ~ "T4",
      grepl("0",  combined_t) ~ "T0",
      TRUE ~ NA_character_
    ),
    
    # --- 统一 N 分期 ---
    N_stage = case_when(
      grepl("0",  combined_n) ~ "N0", # 包含 p0, c0, N0, N0(i+)
      grepl("1",  combined_n) ~ "N1", # 包含 p1, c1, N1, N1a, N1mi
      grepl("2",  combined_n) ~ "N2", # 包含 p2, c2, N2, N2a, N2mi
      TRUE ~ NA_character_
    ),
    
    # --- 统一 M 分期 ---
    M_stage = case_when(
      grepl("0",  combined_m) ~ "M0", # 包含 c0, M0
      grepl("1",  combined_m) ~ "M1", # 包含 c1, M1, p1
      TRUE ~ NA_character_
    )
  )

# 检查清洗结果
table(final_df$T_stage, useNA = "always")
table(final_df$N_stage, useNA = "always")
table(final_df$M_stage, useNA = "always")

library(dplyr)

final_df <- final_df %>%
  mutate(
    # 创建标准化的四级分期变量
    standard_stage = case_when(
      # --- Stage I ---
      combined_stage %in% c("1", "1A", "1B", "I", "IA", "IB", "INOS") ~ "Stage I",
      
      # --- Stage II ---
      combined_stage %in% c("2", "II") ~ "Stage II",
      
      # --- Stage III ---
      combined_stage %in% c("3", "3A", "3B", "3C1", "3C2", "III", "IIIA", "IIIB", "IIIC1", "IIIC2", "IIINOS") ~ "Stage III",
      
      # --- Stage IV ---
      combined_stage %in% c("4A", "4B", "IVA", "IVB") ~ "Stage IV",
      
      # --- 其余判定为未知 ---
      TRUE ~ NA_character_
    )
  )

# 验证清洗后的分布情况
table(final_df$standard_stage, useNA = "always")



final_df <- final_df %>%
  select(
    -combined_n, -combined_m, -combined_t, -combined_stage,
    -`Derived EOD 2018 T Recode (2018+)`, 
    -`Derived EOD 2018 N Recode (2018+)`, 
    -`Derived EOD 2018 M Recode (2018+)`, 
    -`Derived EOD 2018 Stage Group Recode (2018+)`,
    -`Derived AJCC Stage Group, 7th ed (2010-2015)`, 
    -`Derived AJCC T, 7th ed (2010-2015)`, 
    -`Derived AJCC N, 7th ed (2010-2015)`, 
    -`Derived AJCC M, 7th ed (2010-2015)`,
    -`7th Edition Stage Group Recode (2016-2017)`,
    -`Derived SEER Combined T (2016-2017)`, 
    -`Derived SEER Combined N (2016-2017)`, 
    -`Derived SEER Combined M (2016-2017)`
  )

# 方法 A：使用 tidyverse (推荐，语法清晰)
library(tidyverse)

final_df <- final_df %>%
  remove_rownames() %>%            # 先清除可能存在的旧索引
  column_to_rownames("Patient ID") # 将 patient_id 列移至行索引

final_df <- final_df %>%
  select(
    -Sex, 
    -`Year of diagnosis`, 
    -`PRCDA 2020`
  )

# 检查操作后的列名，确认已经精简
colnames(final_df)


final_df <- final_df %>%
  select(
    -`Race recode (W, B, AI, API)`,
    -`Origin recode NHIA (Hispanic, Non-Hisp)`
  )

# 建议给剩下的一列改个简短的名字，方便写代码
final_df <- final_df %>%
  rename(race_ethnicity = `Race and origin recode (NHW, NHB, NHAIAN, NHAPI, Hispanic)`)

# 1. 定义你想检查的列名（支持部分匹配或列号）
cols_to_check <- c( "RX Summ--Surg Prim Site (1998+)", "RX Summ--Scope Reg LN Sur (2003+)", "RX Summ--Surg Oth Reg/Dis (2003+)", "RX Summ--Surg/Rad Seq", "Chemotherapy recode (yes, no/unk)", "RX Summ--Systemic/Sur Seq (2007+)", "Time from diagnosis to treatment in days recode", "Tumor Size Over Time Recode (1988+)")

# 2. 批量运行 table，并强制显示 NA
# 注意：使用 .subset(final_df, cols_to_check) 来提取列
lapply(final_df_clean[cols_to_check], table, useNA = "always")


library(dplyr)

cols_to_drop <- c(
  "Primary Site - labeled", 
  "Behavior code ICD-O-3", 
  "Site recode ICD-O-3/WHO 2008", 
  "TNM 7/CS v0204+ Schema (thru 2017)", 
  "TNM 7/CS v0204+ Schema recode", 
  "AYA site recode 2020 Revision", 
  "Lymphoid neoplasm recode 2021 Revision", 
  "ICCC site recode 3rd edition/IARC 2017", 
  "SEER Brain and CNS Recode", 
  "Site recode ICD-O-3 2023 Revision", 
  "Site recode ICD-O-3 2023 Revision Expanded", 
  "CS Schema - AJCC 6th Edition", 
  "Primary Site", 
  "Behavior recode for analysis", 
  "Derived Summary Grade 2018 (2018+)", # 我们用 Pathological，不用这个衍生版
  "Grade Clinical (2018+)",             # 手术后的病人看病理分级，不看临床分级
  "Laterality", 
  "ICD-O-3 Hist/behav", 
  "ICD-O-3 Hist/behav, malignant", 
  "Histology recode - broad groupings", # 这个分太粗了（全归为腺癌），删掉，我们自己分
  "ICCC site recode extended 3rd edition/IARC 2017", 
  "Site recode ICD-O-3/WHO 2008 (for SIRs)", 
  "Schema ID (2018+)", 
  "AJCC ID (2018+)", 
  "EOD Schema ID Recode (2010+)", 
  "Combined Summary Stage with Expanded Regional Codes (2004+)",
  "Site recode - rare tumors"
)

# 第二步：执行删除，并同时进行【变量构造】
final_df_clean <- final_df %>%
  select(-any_of(cols_to_drop)) %>% # 安全删除上述列表中的列
  mutate(
    # --- 1. 整合分级 (Grade) ---
    # 逻辑：2018+ 使用 Pathological Grade，2017 以前使用旧版 Grade Recode
    final_grade = case_when(
      # 处理 2018+ 的数字编码 (1, 2, 3)
      `Grade Pathological (2018+)` == "1" ~ "G1",
      `Grade Pathological (2018+)` == "2" ~ "G2",
      `Grade Pathological (2018+)` == "3" ~ "G3",
      `Grade Pathological (2018+)` == "9" ~ NA_character_, # 9 通常是 Unknown
      
      # 处理 2017 以前的长文本
      grepl("Grade I$", `Grade Recode (thru 2017)`) ~ "G1",
      grepl("Grade II", `Grade Recode (thru 2017)`) ~ "G2",
      grepl("Grade III", `Grade Recode (thru 2017)`) ~ "G3",
      grepl("Grade IV", `Grade Recode (thru 2017)`) ~ "G3", # 妇科肿瘤通常将 G4 归入 G3
      
      TRUE ~ NA_character_
    ),
    
    # --- 2. 整合组织学分类 (Histology) ---
    # 逻辑：基于 ICD-O-3 原始代码进行临床病理分组
    histology_class = case_when(
      `Histologic Type ICD-O-3` %in% c(8380, 8381, 8382, 8383) ~ "Endometrioid",
      `Histologic Type ICD-O-3` %in% c(8441, 8460, 8461) ~ "Serous",
      `Histologic Type ICD-O-3` %in% c(8310) ~ "ClearCell",
      `Histologic Type ICD-O-3` %in% c(8323) ~ "Mixed",
      `Histologic Type ICD-O-3` %in% c(8140) ~ "Adenocarcinoma_NOS",
      `Histologic Type ICD-O-3` %in% c(8950, 8980) ~ "Carcinosarcoma",
      TRUE ~ "Other"
    ),
    
    # --- 3. 规范化生存变量名（可选，方便后续代码引用） ---
    survival_months = as.numeric(as.character(`Survival months`)),
    is_dead = if_else(`Vital status recode (study cutoff used)` == "Dead", 1, 0)
  )



print("整合后的组织学分布：")
table(final_df_clean$histology_class, useNA = "always")


library(dplyr)

final_df_clean <- final_df_clean %>%
  mutate(
    # --- 1. 肿瘤大小 (连续变量转数值) ---
    # 999, 990-995 等在 SEER 中代表 Unknown 或特殊情况，设为 NA
    tumor_size_mm = as.numeric(as.character(`Tumor Size Over Time Recode (1988+)`)),
    tumor_size_mm = ifelse(tumor_size_mm >= 990, NA, tumor_size_mm),
    
    # --- 2. 淋巴结评估方式 (LCA 重要预测因子) ---
    ln_assessment = case_when(
      grepl("Sentinel", `RX Summ--Scope Reg LN Sur (2003+)`) ~ "Sentinel",
      grepl("4 or more|1 to 3", `RX Summ--Scope Reg LN Sur (2003+)`) ~ "Lymphadenectomy",
      `RX Summ--Scope Reg LN Sur (2003+)` == "None" ~ "None",
      TRUE ~ "Unknown"
    ),
    
    # --- 3. 治疗方案整合 ---
    treatment_type = case_when(
      `Chemotherapy recode (yes, no/unk)` == "Yes" & grepl("Radiation", `RX Summ--Surg/Rad Seq`) ~ "Surg+Chem+Rad",
      `Chemotherapy recode (yes, no/unk)` == "Yes" ~ "Surg+Chem",
      grepl("Radiation", `RX Summ--Surg/Rad Seq`) ~ "Surg+Rad",
      `RX Summ--Surg Prim Site (1998+)` %in% c("30","40","50","60") ~ "Surg_Only",
      TRUE ~ "Other/Unknown"
    )
  )

# 删除不再需要的原始冗长列
final_df_clean <- final_df_clean %>%
  select(
    -`RX Summ--Surg Prim Site (1998+)`,
    -`RX Summ--Scope Reg LN Sur (2003+)`,
    -`RX Summ--Surg Oth Reg/Dis (2003+)`,
    -`RX Summ--Surg/Rad Seq`,
    -`RX Summ--Systemic/Sur Seq (2007+)`,
    -`Time from diagnosis to treatment in days recode`,
    -`Tumor Size Over Time Recode (1988+)`
  )

library(dplyr)

final_df_clean <- final_df_clean %>%
  select(
    -`COD to site recode`,
    -`Survival months flag`,
    -`COD to site rec KM`,
    -`COD to site recode ICD-O-3 2023 Revision`
  )

# 验证剩余列名，确保生存分析核心列还在
# 此时应该保留有：Survival months, Vital status recode, SEER cause-specific death classification 等
colnames(final_df_clean)

final_df_clean <- final_df_clean %>%
  select(-`CoC Accredited Flag (2018+)`)

# 检查一下现在的数据列，应该已经非常精简且统一了
colnames(final_df_clean)






#处理age

final_df_clean <- final_df_clean %>%
  mutate(
    # 假设原字段名比较长，先复制一列短名
    age_label = `Age recode with <1 year olds and 90+`,
    age_num = case_when(
      grepl("^15-19|^20-24|^25-29|^30-34|^35-39|^40-44|^45-49", age_label) ~ "<50",
      grepl("^50-54|^55-59|^60-64", age_label) ~ "50-64",
      grepl("^65-69|^70-74", age_label) ~ "65-74",
      grepl("^75-79|^80-84|^85-89|^90", age_label) ~ ">=75",
      TRUE ~ "Unknown"
    ),
    age_num = factor(age_num, levels = c("<50","50-64","65-74",">=75","Unknown"))
  )

#处理种族

final_df_clean <- final_df_clean %>%
  mutate(
    race2 = case_when(
      `race_ethnicity` == "Non-Hispanic White" ~ "White",
      `race_ethnicity` == "Non-Hispanic Black" ~ "Black",
      is.na(`race_ethnicity`) ~ "Unknown",
      TRUE ~ "Other"
    ),
    race2 = factor(race2, levels = c("White","Black","Other","Unknown"))
  )



#规则：不要把 No/Unknown 视作洁净 “No” —— SEER 将 No 与 Unknown 合并。
#建议：创建二分类 chemo_flag = Yes / NotYes 用于描述或敏感性调整，
#但不放入 LCA 主变量集（因为该变量受治疗决策影响，容易反向因果）。
final_df_clean <- final_df_clean %>%
  mutate(
    chemo_flag = ifelse(`Chemotherapy recode (yes, no/unk)` == "Yes", "Yes", "No_or_Unknown"),
    chemo_flag = factor(chemo_flag, levels = c("Yes","No_or_Unknown"))
  )


#SEER cause-specific death classification & SEER other cause of death classification

#规则：用这两列构造事件变量 event：1 = cancer-specific death, 
#2 = other-cause death, 0 = alive（保证无 NA）

final_df_clean <- final_df_clean %>%
  mutate(
    event = case_when(
      `SEER cause-specific death classification` == "Dead (attributable to this cancer dx)" ~ 1L,
      `SEER other cause of death classification` == "Dead (attributable to causes other than this cancer dx)" ~ 2L,
      TRUE ~ 0L
    )
  )
table(df$event, useNA="always")

#5) Survival months / survival_months / is_dead

final_df_clean <- final_df_clean %>%
  mutate(
    time_months = as.numeric(`Survival months`),
    time_months = ifelse(is.na(time_months), NA_real_, time_months)
  )
# 标注0随访
table(final_df_clean$time_months == 0)
# 微调：
final_df_clean <- final_df_clean %>% mutate(time_months_adj = ifelse(time_months == 0, 0.01, time_months))

#处理死因

library(dplyr)

final_df_clean <- final_df_clean %>%
  mutate(
    # 提取原始 COD 列名
    raw_cod = `COD to site recode ICD-O-3 2023 Revision Expanded (1999+)`,
    
    # 开始归类
    cod_display = case_when(
      raw_cod == "Alive" ~ "Alive",
      raw_cod == "Corpus" ~ "Uterine Cancer",
      
      # 合并心血管类
      raw_cod %in% c("Ischemic heart disease", "Hypertensive disease", 
                     "Other and unspecified disorders of the circulatory system",
                     "Diseases of arteries, arterioles and capillaries",
                     "Pulmonary heart disease and diseases of pulmonary circulation") ~ "Heart Disease",
      
      # 脑血管
      raw_cod == "Cerebrovascular diseases" ~ "Cerebrovascular Disease",
      
      # 合并其他肿瘤 (除了子宫癌以外的所有 Malignant/Leukemia 标签)
      grepl("Malignant|Leukemia|Lymphoma|Carcinoma|Ovary|Cervix|Breast|Lung|Colon|Stomach|Pancreas", raw_cod) ~ "Other Cancers",
      
      # 糖尿病
      raw_cod == "Diabetes Mellitus" ~ "Diabetes",
      
      # 感染与呼吸
      raw_cod %in% c("Septicemia", "COVID (2020+ only)", "Pneumonia and Influenza") ~ "Infections/COVID",
      raw_cod == "Chronic Obstructive Pulmonary Disease and Allied Conditions" ~ "Respiratory Disease",
      
      # 其他所有
      TRUE ~ "Other Non-Cancer Causes"
    )
  )

# 统计展示用的表格 (剔除存活者，仅看死因)
cod_summary <- final_df_clean %>%
  filter(cod_display != "Alive") %>%
  count(cod_display) %>%
  mutate(percentage = n / sum(n) * 100) %>%
  arrange(desc(n))

print(cod_summary)

table(df$`Vital status recode (study cutoff used)`, df$event, useNA="always")


#chuli婚姻状态
final_df_clean <- final_df_clean %>% mutate(
  marital2 = case_when(
    `Marital status at diagnosis` == "Married (including common law)" ~ "Married",
    is.na(`Marital status at diagnosis`) ~ "Unknown",
    TRUE ~ "Unmarried"
  ),
  marital2 = factor(marital2, levels = c("Married","Unmarried","Unknown"))
)


#income
final_df_clean <- final_df_clean %>%
  mutate(income_cat = ifelse(is.na(`Median household income inflation adj to 2023`), "Unknown", `Median household income inflation adj to 2023`),
         # 可将字符串转换成 ordered factor manually 或用 cut 后映射到 quintile
         income_cat = factor(income_cat))
#地区

final_df_clean <- final_df_clean %>% mutate(
  urban = case_when(
    grepl("metropolitan areas ge 1 million", `Rural-Urban Continuum Code`, ignore.case = TRUE) ~ "Metro_large",
    grepl("250,000 to 1 million|lt 250 thousand", `Rural-Urban Continuum Code`, ignore.case = TRUE) ~ "Metro_small",
    grepl("Nonmetropolitan", `Rural-Urban Continuum Code`, ignore.case = TRUE) ~ "Nonmetro",
    TRUE ~ "Unknown"
  ),
  urban = factor(urban, levels = c("Metro_large","Metro_small","Nonmetro","Unknown"))
)



# 需要删除的列名
cols_to_remove <- c(
  "Age recode with <1 year olds and 90+",
  "race_ethnicity",
  "Chemotherapy recode (yes, no/unk)",
  "SEER cause-specific death classification",
  "SEER other cause of death classification",
  "Survival months",
  "COD to site recode ICD-O-3 2023 Revision Expanded (1999+)",
  "Vital status recode (study cutoff used)",
  "Marital status at diagnosis",
  "Median household income inflation adj to 2023",
  "Rural-Urban Continuum Code"
)

# 生成新数据集
data_cleaned <- final_df_clean[ , !colnames(final_df_clean) %in% cols_to_remove ]

saveRDS(data_cleaned,"data_cleaned.rds")
