#选择表达层并进行论文式标准化
source("scripts/00_setup.R")
tcga_se <- readRDS("data_raw/TCGA_LIHC_STAR_Counts.rds")
tcga_clin_raw <- read.csv("data_raw/TCGA_LIHC_clinical_raw.csv", check.names = FALSE)

available <- assayNames(tcga_se)
print(available)
if (!"tpm_unstrand" %in% available) {
  stop("未找到 tpm_unstrand。请保存 assayNames 输出并联系指导教师。")
}

expr_tpm <- assay(tcga_se, "tpm_unstrand")
expr_log <- log2(expr_tpm + 1)
expr_norm <- limma::normalizeBetweenArrays(expr_log, method = "quantile")

cat("原始 TPM 范围：", range(expr_tpm, na.rm = TRUE), "\n")
cat("标准化后范围：", range(expr_norm, na.rm = TRUE), "\n")

# 一位患者只保留一个原发肿瘤样本
sample_barcode <- colnames(expr_norm)
patient_id <- substr(sample_barcode, 1, 12)

# 若一名患者出现多个原发肿瘤样本，保留第一列并记录重复情况。
dup_table <- table(patient_id)
write.csv(
  data.frame(patient = names(dup_table), n_samples = as.integer(dup_table)),
  "results/TCGA_patient_sample_counts.csv",
  row.names = FALSE
)

keep_one <- !duplicated(patient_id)
expr_norm <- expr_norm[, keep_one, drop = FALSE]
colnames(expr_norm) <- patient_id[keep_one]
stopifnot(!anyDuplicated(colnames(expr_norm)))

#Ensembl 编号转基因符号
gene_info <- as.data.frame(rowData(tcga_se))
candidate_cols <- c("gene_name", "external_gene_name", "gene_symbol")
symbol_col <- candidate_cols[candidate_cols %in% colnames(gene_info)][1]
if (is.na(symbol_col)) {
  print(colnames(gene_info))
  stop("找不到基因符号列。")
}

gene_symbol <- as.character(gene_info[[symbol_col]])
expr_df <- as.data.frame(expr_norm, check.names = FALSE)
expr_df$symbol <- gene_symbol

expr_symbol <- expr_df |>
  filter(!is.na(symbol), symbol != "") |>
  group_by(symbol) |>
  summarise(across(where(is.numeric), mean), .groups = "drop") |>
  as.data.frame()
rownames(expr_symbol) <- expr_symbol$symbol
expr_symbol$symbol <- NULL

print(names(paper_coef) %in% rownames(expr_symbol))
stopifnot(all(names(paper_coef) %in% rownames(expr_symbol)))

#整理OS并执行纳排
required <- c("submitter_id", "vital_status", "days_to_death", "days_to_last_follow_up")
missing_cols <- setdiff(required, colnames(tcga_clin_raw))
if (length(missing_cols) > 0) stop(paste("临床字段缺少：", paste(missing_cols, collapse = ", ")))

tcga_clin <- tcga_clin_raw |>
  transmute(
    patient = submitter_id,
    OS_status = ifelse(vital_status == "Dead", 1, 0),
    OS_days = ifelse(vital_status == "Dead", days_to_death, days_to_last_follow_up),
    age = suppressWarnings(as.numeric(age_at_index)),
    sex = sex_at_birth,
    stage = ajcc_pathologic_stage
  ) |>
  mutate(OS_days = suppressWarnings(as.numeric(OS_days))) |>
  distinct(patient, .keep_all = TRUE)

flow_tcga <- tibble(
  step = c("临床原始患者", "有 OS 时间和状态", "OS >= 30 天", "与表达数据匹配"),
  n = c(
    nrow(tcga_clin),
    sum(!is.na(tcga_clin$OS_days) & !is.na(tcga_clin$OS_status)),
    sum(!is.na(tcga_clin$OS_days) & tcga_clin$OS_days >= 30),
    NA_integer_
  )
)

tcga_clin <- tcga_clin |>
  filter(!is.na(OS_days), !is.na(OS_status), OS_days >= 30)
common <- intersect(tcga_clin$patient, colnames(expr_symbol))
tcga_clin <- tcga_clin |>
  filter(patient %in% common) |>
  arrange(match(patient, common))
expr_symbol <- expr_symbol[, tcga_clin$patient, drop = FALSE]
flow_tcga$n[4] <- nrow(tcga_clin)
stopifnot(identical(colnames(expr_symbol), tcga_clin$patient))
write.csv(flow_tcga, "results/Table1_TCGA_cleaning_flow.csv", row.names = FALSE)
write.csv(tcga_clin, "data_clean/TCGA_clinical_clean.csv", row.names = FALSE)
saveRDS(expr_symbol, "data_clean/TCGA_expression_5gene_source.rds")

print(flow_tcga)
print(table(tcga_clin$OS_status))

# 统计死亡、删失数量
event_tab <- table(tcga_clin$OS_status, useNA = "ifany")
event_tab

# 更美观的汇总表
event_summary <- tibble(
  Status = c("死亡(事件)", "存活/删失"),
  n = as.integer(event_tab),
  Percent = scales::percent(as.integer(event_tab)/sum(event_tab), accuracy = 0.1)
)
print(event_summary)
write.csv(event_summary, "results/TCGA_OS_event_summary.csv", row.names = FALSE)

#Part 3: 计算TCGA风险评分
# 使用论文固定公式
expr5_tcga <- t(as.matrix(expr_symbol[names(paper_coef), , drop = FALSE]))
stopifnot(identical(colnames(expr5_tcga), names(paper_coef)))

tcga_model <- cbind(tcga_clin, as.data.frame(expr5_tcga, check.names = FALSE))
tcga_model$risk_score <- as.numeric(expr5_tcga %*% paper_coef)

stopifnot(!anyNA(tcga_model$risk_score))
range(tcga_model$risk_score)
summary(tcga_model$risk_score)
write.csv(tcga_model, "data_clean/TCGA_model_data.csv", row.names = FALSE)
# 连续风险值cox
cox_tcga <- coxph(Surv(OS_days, OS_status) ~ risk_score, data = tcga_model)
cox_tcga_table <- broom::tidy(cox_tcga, exponentiate = TRUE, conf.int = TRUE)
write.csv(cox_tcga_table, "results/TCGA_continuous_risk_cox.csv", row.names = FALSE)
print(cox_tcga_table)


# 建立三种截点
cut_paper <- paper_cutoff
cut_median <- median(tcga_model$risk_score, na.rm = TRUE)

cut_obj <- surv_cutpoint(
  tcga_model,
  time = "OS_days",
  event = "OS_status",
  variables = "risk_score",
  minprop = 0.10
)
cut_optimal <- cut_obj$cutpoint["risk_score", "cutpoint"]

make_group <- function(score, cutoff) {
  factor(ifelse(score > cutoff, "High", "Low"), levels = c("Low", "High"))
}

tcga_model$group_paper <- make_group(tcga_model$risk_score, cut_paper)
tcga_model$group_median <- make_group(tcga_model$risk_score, cut_median)
tcga_model$group_optimal <- make_group(tcga_model$risk_score, cut_optimal)

cutoffs_tcga <- tibble(
  method = c("Paper", "Median", "Optimal"),
  cutoff = c(cut_paper, cut_median, cut_optimal),
  n_low = c(sum(tcga_model$group_paper == "Low"),
            sum(tcga_model$group_median == "Low"),
            sum(tcga_model$group_optimal == "Low")),
  n_high = c(sum(tcga_model$group_paper == "High"),
             sum(tcga_model$group_median == "High"),
             sum(tcga_model$group_optimal == "High"))
)
print(cutoffs_tcga)
write.csv(cutoffs_tcga, "results/TCGA_cutoffs_and_counts.csv", row.names = FALSE)
write.csv(tcga_model, "data_clean/TCGA_model_data_with_groups.csv", row.names = FALSE)


# 高低风险组 log-rank p 值 ------------------------------------------------------
# paper cutoff分组
#sd_paper <- survdiff(Surv(OS_days, OS_status) ~ group_paper, data = tcga_model)
#sd_paper

# median分组
sd_median <- survdiff(Surv(OS_days, OS_status) ~ group_median, data = tcga_model)
sd_median

# optimal cutoff分组
sd_optimal <- survdiff(Surv(OS_days, OS_status) ~ group_optimal, data = tcga_model)
sd_optimal


#绘制TCGA 三种曲线 【error】
plot_km <- function(data, group_col, title, file) {
  required_cols <- c("OS_days","OS_status", group_col)
  stopifnot(all(required_cols %in% colnames(data)))
  data <- data[complete.cases(data[,required_cols, drop=FALSE]), ]
  data$plot_group <- factor(data[[group_col]], levels=c("Low", "High"))
  print(table(data$plot_group, useNA="ifany"))
  if (sum(table(data$plot_group)>0)<2){
    stop("当前分组只有一组患有，不能绘制两组KM曲线。")
  }
#  f <- as.formula(paste0("Surv(OS_days, OS_status) ~ ", group_col))
  fit <- survival::survfit(
    survival::Surv(OS_days, OS_status)~plot_group, 
    data = data
    )
  g <- survminer::ggsurvplot(
    fit, data = data, pval = TRUE, risk.table = TRUE,
    conf.int = FALSE, palette = c("#0072B2", "#D55E00"),
    xlab = "Overall survival (days)", ylab = "Survival probability",
    legend.title = "Risk group", legend.labs = c("Low", "High"),
    title = title
  )
  dir.create(dirname(file),recursive=TRUE, showWarnings = FALSE)
  pdf(file, width = 7.2, height = 7)
  print(g)
  dev.off()
}




plot_km(tcga_model, "group_paper", "TCGA: paper cutoff", "figures/Fig3A_TCGA_KM_paper.pdf"){
  # 1. 打开 PDF 设备（关键：加上 onefile = FALSE）
  pdf(filename, width = 6, height = 5, onefile = FALSE)
  
  # 2. 生成图表对象（这里假设你原来的代码是用 ggsurvplot 生成的）
  plot_object <- ggsurvplot(
    model, 
    data = ..., # 你的数据
    # ... 其他参数 ...
  )
  
  # 3. 显式打印图表对象（关键：加上 newpage = FALSE）
  print(plot_object, newpage = FALSE)
  
  # 4. 关闭 PDF 设备
  dev.off()
}
plot_km(tcga_model, "group_median", "TCGA: median cutoff", "figures/Fig3B_TCGA_KM_median.pdf"){
  # 1. 打开 PDF 设备（关键：加上 onefile = FALSE）
  pdf(filename, width = 6, height = 5, onefile = FALSE)
  
  # 2. 生成图表对象（这里假设你原来的代码是用 ggsurvplot 生成的）
  plot_object <- ggsurvplot(
    model, 
    data = ..., # 你的数据
    # ... 其他参数 ...
  )
  
  # 3. 显式打印图表对象（关键：加上 newpage = FALSE）
  print(plot_object, newpage = FALSE)
  
  # 4. 关闭 PDF 设备
  dev.off()
}
plot_km(tcga_model, "group_optimal", "TCGA: optimal cutoff", "figures/Fig3C_TCGA_KM_optimal.pdf"){
  # 1. 打开 PDF 设备（关键：加上 onefile = FALSE）
  pdf(filename, width = 6, height = 5, onefile = FALSE)
  
  # 2. 生成图表对象（这里假设你原来的代码是用 ggsurvplot 生成的）
  plot_object <- ggsurvplot(
    model, 
    data = ..., # 你的数据
    # ... 其他参数 ...
  )
  
  # 3. 显式打印图表对象（关键：加上 newpage = FALSE）
  print(plot_object, newpage = FALSE)
  
  # 4. 关闭 PDF 设备
  dev.off()
}





#计算TCGA 1/3/5 年timeROC
roc_tcga <- timeROC(
  T = tcga_model$OS_days,
  delta = tcga_model$OS_status,
  marker = tcga_model$risk_score,
  cause = 1,
  weighting = "marginal",
  times = c(365, 1095, 1825),
  iid = TRUE
)

auc_tcga <- tibble(
  cohort = "TCGA-LIHC",
  time = c("1 year", "3 years", "5 years"),
  AUC = as.numeric(roc_tcga$AUC)
)
write.csv(auc_tcga, "results/TCGA_timeROC_AUC.csv", row.names = FALSE)

pdf("figures/Fig4_TCGA_timeROC.pdf", width = 6.5, height = 6)
plot(roc_tcga, time = 365, col = "#D55E00", lwd = 2)
plot(roc_tcga, time = 1095, col = "#0072B2", lwd = 2, add = TRUE)
plot(roc_tcga, time = 1825, col = "#009E73", lwd = 2, add = TRUE)
abline(0, 1, lty = 2, col = "grey60")
legend("bottomright",
       legend = paste0(auc_tcga$time, " AUC=", sprintf("%.3f", auc_tcga$AUC)),
       col = c("#D55E00", "#0072B2", "#009E73"), lwd = 2, bty = "n")
dev.off()
print(auc_tcga)

#绘制风险值、生存状态和五基因热图
risk_plot_data <- tcga_model |>
  arrange(risk_score) |>
  mutate(order = row_number())

p1 <- ggplot(risk_plot_data, aes(order, risk_score, color = group_median)) +
  geom_point(size = 1.4) +
  geom_hline(yintercept = cut_median, linetype = 2) +
  scale_color_manual(values = c(Low = "#0072B2", High = "#D55E00")) +
  labs(x = "Patients sorted by risk", y = "Risk score", color = NULL) +
  theme_classic()

p2 <- ggplot(risk_plot_data, aes(order, OS_days, color = factor(OS_status))) +
  geom_point(size = 1.4) +
  scale_color_manual(values = c("0" = "#0072B2", "1" = "#D55E00"),
                     labels = c("Alive/censored", "Dead")) +
  labs(x = "Patients sorted by risk", y = "OS (days)", color = NULL) +
  theme_classic()

ggsave("figures/Fig2_TCGA_risk_and_status.pdf", p1 / p2, width = 7, height = 7)

ordered_ids <- risk_plot_data$patient
heat_mat <- t(as.matrix(risk_plot_data[, names(paper_coef)]))
colnames(heat_mat) <- ordered_ids
ann <- data.frame(Risk = risk_plot_data$group_median)
rownames(ann) <- ordered_ids
pdf("figures/SuppFig_TCGA_5gene_heatmap.pdf", width = 10, height = 4.5)
pheatmap(heat_mat, annotation_col = ann, show_colnames = FALSE,
         cluster_cols = FALSE, border_color = NA,
         color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100))
dev.off()



