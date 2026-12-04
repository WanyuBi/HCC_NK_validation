# Survival Modeling & External Validation (R)

Portfolio repo — methods-focused. 
Demonstrates the survival-analysis workflow that also underpins environmental-epidemiology / aging-cohort research: 
data cleaning & harmonization, Cox regression, Kaplan–Meier stratification, time-dependent ROC, and cross-cohort / cross-platform external validation.

## What this project does
Reproduces and independently validates a published **prognostic risk model** end-to-end:

1. **Data acquisition & cleaning** — download public cohorts, normalize expression, de-duplicate
   samples, match clinical follow-up (OS time + status), apply eligibility/censoring rules.
2. **Risk-score construction** — apply a fixed set of model coefficients (no re-fitting) to compute
   each subject's continuous risk score.
3. **Cox proportional-hazards regression** — treat the risk score as a continuous covariate; report
   **HR (95% CI)** and p-value.
4. **Kaplan–Meier + log-rank** — stratify into low/high risk under three cutoff strategies
   (fixed / median / data-driven optimal).
5. **Time-dependent ROC (timeROC)** — 1-, 3-, 5-year discrimination (AUC).
6. **External validation** — train/verify on an RNA-seq cohort, then validate the *same* model on an
   independent microarray cohort (cross-platform harmonization + generalization test).

## Headline results
| Metric | Discovery (RNA-seq, n=344) | External (microarray, n=221) |
|---|---|---|
| Cox HR (95% CI) | 1.76 (1.33–2.33) | 1.80 (1.17–2.79) |
| Cox p | < 0.0001 | 0.008 |
| KM log-rank (optimal cutoff) | < 0.0001 | < 0.0001 |
| timeROC AUC @ 1/3/5 yr | 0.699 / 0.690 / 0.606 | 0.677 / 0.656 / 0.559 |

## Tech stack
R 4.6 · `survival` · `survminer` · `timeROC` · `TCGAbiolinks` · `GEOquery` · `limma` · `tidyverse` · `broom` · `pheatmap`

## Reproduce
```r
# 1. install.packages(c("survival","survminer","timeROC","TCGAbiolinks","GEOquery","limma","tidyverse","broom"))
# 2. run scripts in order (data download is handled by TCGAbiolinks / GEOquery):
source("R/00_config.R")             # coefficients + make_group()
source("R/01_tcga_clean.R")         # TCGA-LIHC download + harmonization
source("R/02_tcga_model.R")         # risk score, Cox, KM, timeROC
source("R/03_gse_external.R")       # GSE14520 external validation
source("R/04_geo_validation.R")     # GEO harmonization
source("R/05_sensitivity_compare.R")# GEO risk score, Cox, KM, timeROC
```

## Data
Public data only — TCGA-LIHC (GDC) and GEO GSE14520. 
