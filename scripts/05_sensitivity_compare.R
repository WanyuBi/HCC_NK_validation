
# 5.1 使用同一论文公式计算风险值 -------------------------------------------------------

expr5_gse <- t(as.matrix(gse_symbol[names(paper_coef), , drop = FALSE]))
stopifnot(identical(colnames(expr5_gse), names(paper_coef)))

gse_model <- cbind(gse_clin, as.data.frame(expr5_gse, check.names = FALSE))
gse_model$risk_score <- as.numeric(expr5_gse %*% paper_coef)
stopifnot(!anyNA(gse_model$risk_score))
summary(gse_model$risk_score)

write.csv(gse_model, "data_clean/GSE14520_model_data.csv", row.names = FALSE)

# 5.2 外部连续 Cox ------------------------------------------------------------

cox_gse <- coxph(Surv(OS_months, OS_status) ~ risk_score, data = gse_model)
cox_gse_table <- broom::tidy(cox_gse, exponentiate = TRUE, conf.int = TRUE)
write.csv(cox_gse_table, "results/GSE14520_continuous_risk_cox.csv", row.names = FALSE)
print(cox_gse_table)

# 5.3 外部队列三种截点 ------------------------------------------------------------

gse_cut_paper <- paper_cutoff
gse_cut_median <- median(gse_model$risk_score, na.rm = TRUE)
gse_cut_obj <- surv_cutpoint(
  gse_model, time = "OS_months", event = "OS_status",
  variables = "risk_score", minprop = 0.10
)
gse_cut_optimal <- gse_cut_obj$cutpoint["risk_score", "cutpoint"]

gse_model$group_paper <- make_group(gse_model$risk_score, gse_cut_paper)
gse_model$group_median <- make_group(gse_model$risk_score, gse_cut_median)
gse_model$group_optimal <- make_group(gse_model$risk_score, gse_cut_optimal)

cutoffs_gse <- tibble(
  method = c("Paper", "Median", "Optimal exploratory"),
  cutoff = c(gse_cut_paper, gse_cut_median, gse_cut_optimal),
  n_low = c(sum(gse_model$group_paper == "Low"),
            sum(gse_model$group_median == "Low"),
            sum(gse_model$group_optimal == "Low")),
  n_high = c(sum(gse_model$group_paper == "High"),
             sum(gse_model$group_median == "High"),
             sum(gse_model$group_optimal == "High"))
)
write.csv(cutoffs_gse, "results/GSE14520_cutoffs_and_counts.csv", row.names = FALSE)
write.csv(gse_model, "data_clean/GSE14520_model_data_with_groups.csv", row.names = FALSE)
print(cutoffs_gse)

cox_paper <- coxph(Surv(OS_months, OS_status) ~ group_paper, data = gse_model)
broom::tidy(cox_paper, exponentiate = TRUE, conf.int = TRUE)

cox_median <- coxph(Surv(OS_months, OS_status) ~ group_median, data = gse_model)
broom::tidy(cox_median, exponentiate = TRUE, conf.int = TRUE)

cox_optimal <- coxph(Surv(OS_months, OS_status) ~ group_optimal, data = gse_model)
broom::tidy(cox_optimal, exponentiate = TRUE, conf.int = TRUE)

# 高低风险组log-rank p值 --------------------------------------------------------

# paper cutoff
fit_paper <- surv_fit(Surv(OS_months, OS_status) ~ group_paper, data = gse_model)
surv_pvalue(fit_paper, data = gse_model)

# median cutoff
fit_median <- surv_fit(Surv(OS_months, OS_status) ~ group_median, data = gse_model)
surv_pvalue(fit_median, data = gse_model)

# optimal cutoff
fit_opt <- surv_fit(Surv(OS_months, OS_status) ~ group_optimal, data = gse_model)
surv_pvalue(fit_opt, data = gse_model)

# 5.4 外部 KM 曲线 [error]------------------------------------------------------------

plot_km_gse <- function(data, group_col, title, file) {
  data[[group_col]] <- factor(data[[group_col]], levels = c("Low", "High"))
  f <- as.formula(paste0("Surv(OS_months, OS_status) ~ ", group_col))
  fit <- surv_fit(f, data = data)
  g <- ggsurvplot(
    fit, data = data, pval = TRUE, risk.table = TRUE,
    conf.int = FALSE, palette = c("#0072B2", "#D55E00"),
    xlab = "Overall survival (months)", ylab = "Survival probability",
    legend.title = "Risk group", 
    legend.labs = c("Low", "High"), title = title,legend = "right"
  )
  pdf(file, width = 7.2, height = 7)
  print(g)
  dev.off()
}

plot_km_gse(gse_model, "group_paper", "GSE14520: paper cutoff",
            "figures/Fig5A_GSE14520_KM_paper.pdf")
plot_km_gse(gse_model, "group_median", "GSE14520: median cutoff",
            "figures/Fig5B_GSE14520_KM_median.pdf")
plot_km_gse(gse_model, "group_optimal", "GSE14520: optimal cutoff (exploratory)",
            "figures/Fig5C_GSE14520_KM_optimal.pdf")


# 5.5 外部 1/3/5 年 timeROC --------------------------------------------------

roc_gse <- timeROC(
  T = gse_model$OS_months,
  delta = gse_model$OS_status,
  marker = gse_model$risk_score,
  cause = 1,
  weighting = "marginal",
  times = c(12, 36, 60),
  iid = TRUE
)

auc_gse <- tibble(
  cohort = "GSE14520",
  time = c("1 year", "3 years", "5 years"),
  AUC = as.numeric(roc_gse$AUC)
)
write.csv(auc_gse, "results/GSE14520_timeROC_AUC.csv", row.names = FALSE)

pdf("figures/Fig6_GSE14520_timeROC.pdf", width = 6.5, height = 6)
plot(roc_gse, time = 12, col = "#D55E00", lwd = 2)
plot(roc_gse, time = 36, col = "#0072B2", lwd = 2, add = TRUE)
plot(roc_gse, time = 60, col = "#009E73", lwd = 2, add = TRUE)
abline(0, 1, lty = 2, col = "grey60")
legend("bottomright",
       legend = paste0(auc_gse$time, " AUC=", sprintf("%.3f", auc_gse$AUC)),
       col = c("#D55E00", "#0072B2", "#009E73"), lwd = 2, bty = "n")
dev.off()
print(auc_gse)
