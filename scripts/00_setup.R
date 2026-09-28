options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_pkgs <- c(
  "tidyverse", "survival", "survminer", "timeROC",
  "pheatmap", "patchwork", "broom", "here"
)
need_cran <- setdiff(cran_pkgs, rownames(installed.packages()))
if (length(need_cran) > 0) install.packages(need_cran)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
bioc_pkgs <- c("TCGAbiolinks", "SummarizedExperiment", "GEOquery", "limma")
need_bioc <- setdiff(bioc_pkgs, rownames(installed.packages()))
if (length(need_bioc) > 0) BiocManager::install(need_bioc, ask = FALSE)

library(tidyverse)
library(survival)
library(survminer)
library(timeROC)
library(pheatmap)
library(patchwork)
library(broom)
library(TCGAbiolinks)
library(SummarizedExperiment)
library(GEOquery)
library(limma)

set.seed(20260822)
cat("全部包加载成功。\n")


project_dir <- "C:/HCC_NK_validation"
setwd(project_dir)

paper_coef <- c(
  IL18RAP = -1.08665,
  CHP1    = -0.43843,
  VAMP2   = -0.33298,
  PIK3R1  = -0.19419,
  PRKCD   = -0.24772
)
paper_cutoff <- -4.3882
#paper_cutoff <- -6

make_group <- function(score, cutoff) {
  factor(ifelse(score > cutoff, "High", "Low"),
         levels = c("Low", "High"))
}

stopifnot(length(paper_coef) == 5)
print(paper_coef)
