# 00_common.R: Shared covariate definitions and analytical panel loader
# Covariates: 21 baseline variables in Model 3 (6 demographic/surgical factors + 2 comorbidities + 13 preoperative laboratory tests)
suppressPackageStartupMessages({ library(tidyverse); library(splines); library(survival) })
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) { RhpcBLASctl::blas_set_num_threads(1); RhpcBLASctl::omp_set_num_threads(1) }
OUT <- "data/derived/"
RES <- "results/"
dir.create(RES, recursive = TRUE, showWarnings = FALSE)

CONT <- c("age", "bmi", "anes_h", paste0("lab_", c("hb", "platelet", "wbc", "aptt", "ptinr", "glucose", "bun", "albumin",
                                               "ast", "alt", "creatinine", "sodium", "potassium")))
BINV <- c("male", "emop", "asa3plus", "dm", "htn")
COV  <- c(CONT, BINV)                                                              # Full covariate set: Model 3 (21 variables)
COVR <- c("age", "male", "bmi", "emop", "asa3plus", "anes_h")                      # Reduced covariate set: Model 2 (6 demographic/surgical factors)
cov_f  <- paste(COV, collapse = " + ")
covr_f <- paste(COVR, collapse = " + ")

coh <- read_csv(paste0(OUT, "cohort.csv.gz"), show_col_types = FALSE)
cov <- read_csv(paste0(OUT, "cov.csv.gz"), show_col_types = FALSE) %>%
  mutate(across(all_of(CONT), ~ as.numeric(scale(.x))))                            # Standardize continuous covariates for numerical stability
pan <- read_csv(paste0(OUT, "panel.csv.gz"), show_col_types = FALSE) %>%
  left_join(cov, by = "subject_id") %>%
  mutate(si10 = si * 10,                                                           # Effect estimates per 0.1-unit increase in shock index (SI)
         log_n = log(n_l1 + 1),                                                    # Log(previous-day SI measurement count + 1)
         between10 = run_mean * 10, within10 = (si - run_mean) * 10,               # Between-patient running mean and within-patient deviation
         hr10 = hr / 10, sbp10 = sbp / 10)                                         # Per 10 beats/min and per 10 mmHg
cat("Panel loaded:", nrow(pan), "patient-days,", n_distinct(pan$subject_id), "patients,", sum(pan$event), "events\n")
