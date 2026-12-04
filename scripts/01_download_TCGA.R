source("scripts/00_setup.R")

query <- GDCquery(
  project = "TCGA-LIHC",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  experimental.strategy = "RNA-Seq",
  workflow.type = "STAR - Counts",
  sample.type =c("Primary Tumor", "Solid Tissue Normal")
)

GDCdownload(
  query,
  method = "api",
  files.per.chunk = 10,
  directory = "data_raw/GDCdata"
)

tcga_se <- GDCprepare(
  query,
  directory = "data_raw/GDCdata",
  summarizedExperiment = TRUE
)
saveRDS(tcga_se, "data_raw/TCGA_LIHC_STAR_Counts.rds")

#readRDS('data_raw/TCGA_LIHC_STAR_Counts.rds')

tcga_clin_raw <- GDCquery_clinic(project = "TCGA-LIHC", type = "clinical")
write.csv(tcga_clin_raw, "data_raw/TCGA_LIHC_clinical_raw.csv", row.names = FALSE)

cat("表达对象：", class(tcga_se), "\n")
cat("维度：", dim(tcga_se), "\n")
print(assayNames(tcga_se))
cat("临床行列：", dim(tcga_clin_raw), "\n")

View(tcga_clin_raw)
