
# 下载 Series Matrix --------------------------------------------------------

source("scripts/00_setup.R")

options(timeout = 600) 

gse_list <- getGEO(
  "GSE14520",
  GSEMatrix = TRUE,
  AnnotGPL = TRUE,
  getGPL = TRUE,
  destdir = "data_raw/GEO"
)

# GPL3921 平台的 series matrix（含表达矩阵 + 样本信息）
# https://ftp.ncbi.nlm.nih.gov/geo/series/GSE14nnn/GSE14520/matrix/GSE14520-GPL3921_series_matrix.txt.gz

# GPL571 平台的 series matrix（另一个平台，若不需要可跳过）
# https://ftp.ncbi.nlm.nih.gov/geo/series/GSE14nnn/GSE14520/matrix/GSE14520-GPL571_series_matrix.txt.gz

# 平台注释文件（AnnotGPL = TRUE 时需要）
# https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL3nnn/GPL3921/annot/GPL3921.annot.gz
# https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL5nnn/GPL571/annot/GPL571.annot.gz

# 本地读取 series matrix（不需要再联网）
gse_list <- getGEO(
  filename = "data_raw/GEO/GSE14520-GPL3921_series_matrix.txt.gz",
  destdir  = "data_raw/GEO",
  GSEMatrix = TRUE,
  AnnotGPL = TRUE,
  getGPL   = TRUE
)
gse_list <- list(gse_list)

platform_table <- tibble(
  index = seq_along(gse_list),
  platform = sapply(gse_list, annotation),
  n_samples = sapply(gse_list, ncol)
)
print(platform_table)
write.csv(platform_table, "results/GSE14520_platforms.csv", row.names = FALSE)

idx <- which(platform_table$platform == "GPL3921")
if (length(idx) == 0) stop("未找到 GPL3921，请把平台表交给指导教师。")
gse_eset <- gse_list[[idx[1]]]
saveRDS(gse_eset, "data_raw/GEO/GSE14520_GPL3921_eset.rds")



# 下载 GEO 补充临床表 ------------------------------------------------------------

clinical_url <- paste0(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE14nnn/",
  "GSE14520/suppl/GSE14520_Extra_Supplement.txt.gz"
)
download.file(
  clinical_url,
  "data_raw/GEO/GSE14520_Extra_Supplement.txt.gz",
  mode = "wb"
)

gse_clin_raw <- read.delim(
  gzfile("data_raw/GEO/GSE14520_Extra_Supplement.txt.gz"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
print(colnames(gse_clin_raw))


