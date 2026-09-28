
# 判断芯片数据是否需要 log2 ---------------------------------------------------------

source("scripts/00_setup.R")
gse_eset <- readRDS("data_raw/GEO/GSE14520_GPL3921_eset.rds")
gse_probe <- exprs(gse_eset)

quantile(gse_probe, probs = c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE)
if (quantile(gse_probe, 0.99, na.rm = TRUE) > 100) {
  gse_probe <- log2(gse_probe + 1)
  message("检测到原始强度，已执行 log2(x+1)。")
} else {
  message("数值看起来已在 log2 尺度，不重复转换。")
}
gse_probe <- normalizeBetweenArrays(gse_probe, method = "quantile")


# 探针映射到基因符号 ---------------------------------------------------------------


fd <- fData(gse_eset)
symbol_candidates <- grep("gene.?symbol|symbol", colnames(fd),
                          ignore.case = TRUE, value = TRUE)
if (length(symbol_candidates) == 0) {
  print(colnames(fd))
  stop("fData 中找不到 gene symbol 列。")
}
symbol_col_geo <- symbol_candidates[1]
probe_anno <- tibble(
  probe = rownames(fd),
  symbol = as.character(fd[[symbol_col_geo]])
) |>
  mutate(
    symbol = sub(" ///.*$", "", symbol),
    symbol = sub(";.*$", "", symbol),
    symbol = trimws(symbol)
  )

gse_df <- as.data.frame(gse_probe, check.names = FALSE)
gse_df$probe <- rownames(gse_df)
gse_symbol <- gse_df |>
  inner_join(probe_anno, by = "probe") |>
  filter(!is.na(symbol), symbol != "", symbol != "---") |>
  select(-probe) |>
  group_by(symbol) |>
  summarise(across(where(is.numeric), mean), .groups = "drop") |>
  as.data.frame()
rownames(gse_symbol) <- gse_symbol$symbol
gse_symbol$symbol <- NULL

print(names(paper_coef) %in% rownames(gse_symbol))
stopifnot(all(names(paper_coef) %in% rownames(gse_symbol)))


# 清洗外部队列临床资料并按 GSM 合并 -----------------------------------------------------

gse_clin_raw <- read.delim(
  gzfile("data_raw/GEO/GSE14520_Extra_Supplement.txt.gz"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

gse_clin <- gse_clin_raw |>
  transmute(
    gsm = Affy_GSM,
    tissue = `Tissue Type`,
    OS_status = suppressWarnings(as.numeric(`Survival status`)),
    OS_months = suppressWarnings(as.numeric(`Survival months`))
  ) |>
  filter(
    tissue == "Tumor",
    !is.na(gsm), gsm != "",
    !is.na(OS_status),
    !is.na(OS_months), OS_months >= 1
  ) |>
  distinct(gsm, .keep_all = TRUE)

common_gsm <- intersect(gse_clin$gsm, colnames(gse_symbol))
gse_clin <- gse_clin |>
  filter(gsm %in% common_gsm) |>
  arrange(match(gsm, common_gsm))
gse_symbol <- gse_symbol[, gse_clin$gsm, drop = FALSE]
stopifnot(identical(colnames(gse_symbol), gse_clin$gsm))

flow_gse <- tibble(
  step = c("补充临床表全部行", "肿瘤样本", "有 OS 且 >= 1 月", "与 GPL3921 表达匹配"),
  n = c(nrow(gse_clin_raw),
        sum(gse_clin_raw$`Tissue Type` == "Tumor", na.rm = TRUE),
        sum(gse_clin_raw$`Tissue Type` == "Tumor" &
              suppressWarnings(as.numeric(gse_clin_raw$`Survival months`)) >= 1,
            na.rm = TRUE),
        nrow(gse_clin))
)
write.csv(flow_gse, "results/Table1_GSE14520_cleaning_flow.csv", row.names = FALSE)
print(flow_gse)
print(table(gse_clin$OS_status))

