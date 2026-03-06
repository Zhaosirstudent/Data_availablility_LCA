# 1. 计算全人群及各组的中位生存时间 (Median Survival Time)
library(survival)
s_fit <- survfit(Surv(time, status_any) ~ LCA_class, data = df)
print(s_fit) # 输出结果中 'median' 一列即为中位生存时间

# 2. 计算中位随访时间 (Median Follow-up, 使用反向 KM 法)
follow_up_fit <- survfit(Surv(time, status_any == 0) ~ 1, data = df)
print(follow_up_fit)

# 3. 计算 LCA 分类的平均置信度 (Median Max Posterior Probability)
median_pp <- median(df$max_posterior, na.rm = TRUE)
cat("中位后验概率为:", median_pp)



# 1. 安装并加载包
if(!require(tableone)) install.packages("tableone")
library(tableone)

# 2. 选择你想要展示在表中的变量
vars_to_show <- c("age_cat", "race", "stage", "grade", "histol", 
                  "tumor_size_cat", "marital2", "income_cat", 
                  "urban", "treatment", "chemo")

# 3. 创建基线特征表，按 LCA_class 分组对比
tab1 <- CreateTableOne(vars = vars_to_show, 
                       strata = "LCA_class", 
                       data = df, 
                       addOverall = TRUE)

# 4. 打印结果（分类变量显示百分比）
print(tab1, formatOptions = list(big.mark = ","), showAllLevels = TRUE)

# 5. 导出到 CSV 方便粘贴到 Word
write.csv(print(tab1, printToggle = FALSE), "baseline_characteristics.csv")
