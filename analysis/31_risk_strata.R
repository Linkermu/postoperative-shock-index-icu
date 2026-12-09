# 31_risk_strata.R: Baseline risk stratification guided by the PATH statement for unplanned ICU admission (Fig. 3, Fig. S6)
# 1) 10-fold cross-fitted logistic ridge regression (glmnet, alpha = 0) using all 21 Model 3 covariates excluding SI; DeLong C statistic & calibration
# 2) Relative scale: quartile-specific HRs (Q1-Q4) in Model 3 time-dependent Cox with 3-df Wald heterogeneity test and continuous trend interaction
# 3) Absolute scale: discrete-time logistic model estimating 7-day absolute risk difference (sustained P75 vs P25 SI across days 1-7) with 500 patient-clustered bootstraps
# Outputs: data/derived/A21_risk.csv.gz; results/A21_risk_strata.csv, A21_risk_tests.csv, A21_risk_calib.csv, A21_risk_coef.csv, A21_risk_boot.csv
# Usage: R_PROFILE=/dev/null Rscript analysis/31_risk_strata.R > logs/A21.log 2>&1
source("00_common.R")
suppressPackageStartupMessages({ library(glmnet); library(pROC); library(parallel) })
t0 <- Sys.time()

# ====================== 1. Baseline risk model (10-fold cross-fitted ridge regression) ======================
pl <- pan %>% group_by(subject_id) %>% summarise(yy = max(event), .groups = "drop") %>% left_join(cov, by = "subject_id")
X <- as.matrix(pl[, COV])                                                                   # Continuous predictors standardized in 00_common.R
cat("Patients:", nrow(pl), ", ICU events:", sum(pl$yy), ", predictors:", ncol(X), "\n")

set.seed(2026)
fd <- sample(rep(1:10, length.out = nrow(pl)))                                              # Outer 10 folds
cf <- bind_rows(lapply(1:10, function(k) {
  cv <- cv.glmnet(X[fd != k, ], pl$yy[fd != k], family = "binomial", alpha = 0, nfolds = 10)   # Inner 10-fold CV for ridge penalty lambda.min
  tibble(idx = which(fd == k), lp = as.vector(predict(cv, X[fd == k, , drop = FALSE], s = "lambda.min", type = "link")),
         fold = k, lambda = cv$lambda.min)
}))
pl$lp <- NA_real_; pl$lp[cf$idx] <- cf$lp
pl <- pl %>% mutate(risk = plogis(lp), lpz = as.numeric(scale(lp)),
                    rq = factor(ntile(risk, 4), levels = 1:4, labels = paste0("Q", 1:4)))
cat("Fold lambda.min values:", paste(signif(unique(cf$lambda), 3), collapse = ", "), "\n")

# Full-cohort ridge coefficients (for summary reporting only; not used for risk grouping)
set.seed(2026)
cv_all <- cv.glmnet(X, pl$yy, family = "binomial", alpha = 0, nfolds = 10)
coefs <- tibble(term = rownames(coef(cv_all, s = "lambda.min")), coef = as.vector(coef(cv_all, s = "lambda.min"))) %>%
  mutate(OR = exp(coef), lambda = cv_all$lambda.min)
print(as.data.frame(coefs %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))))

# Cross-fitted discrimination and calibration
ro <- roc(pl$yy, pl$risk, quiet = TRUE)
auc_ci <- as.numeric(ci.auc(ro, method = "delong"))                                         # Lower, estimate, upper
cal_int <- coef(glm(yy ~ offset(lp), family = binomial, data = pl))[1]                      # Calibration-in-the-large (ideal = 0)
cal_slp <- coef(glm(yy ~ lp, family = binomial, data = pl))[2]                              # Calibration slope (ideal = 1)
cat(sprintf("C statistic %.3f (%.3f-%.3f); calibration intercept %.3f; calibration slope %.3f\n", auc_ci[2], auc_ci[1], auc_ci[3], cal_int, cal_slp))
calib <- pl %>% mutate(dec = ntile(risk, 10)) %>% group_by(dec) %>%
  summarise(n = n(), events = sum(yy), pred = mean(risk), obs = mean(yy), .groups = "drop") %>%
  mutate(obs_lo = mapply(function(x, n) binom.test(x, n)$conf.int[1], events, n),           # Exact Clopper-Pearson 95% CI
         obs_hi = mapply(function(x, n) binom.test(x, n)$conf.int[2], events, n))
print(as.data.frame(calib %>% mutate(across(where(is.double), ~ signif(.x, 3)))))

# ====================== 2. Relative scale: quartile-specific HRs (Model 3 time-dependent Cox) ======================
d <- pan %>% left_join(pl %>% select(subject_id, rq, lpz), by = "subject_id")
cx <- coxph(as.formula(paste("Surv(tstart, tstop, event) ~ si10:rq + rq + log_n +", cov_f)), data = d, cluster = subject_id)
nm <- paste0("si10:rq", paste0("Q", 1:4))
b <- coef(cx)[nm]; V <- vcov(cx)[nm, nm]                                                    # Robust variance-covariance matrix
L <- cbind(-1, diag(3))                                                                     # Contrast Q2-Q4 slopes against Q1
p_het <- pchisq(as.numeric(t(L %*% b) %*% solve(L %*% V %*% t(L)) %*% (L %*% b)), df = 3, lower.tail = FALSE)
cc <- coxph(as.formula(paste("Surv(tstart, tstop, event) ~ si10 * lpz + log_n +", cov_f)), data = d, cluster = subject_id)
sc <- summary(cc)$coefficients["si10:lpz", ]
cat(sprintf("4-quartile heterogeneity Wald P = %.3f; continuous trend interaction P = %.3f (HR ratio per 1 SD = %.2f)\n",
            p_het, sc[["Pr(>|z|)"]], exp(sc[["coef"]])))

strata <- d %>% group_by(rq) %>%
  summarise(n = n_distinct(subject_id), events = sum(event), pdays = sum(tstop - tstart),
            pd_le_p25 = mean(si10 <= quantile(d$si10, 0.25)), pd_ge_p75 = mean(si10 >= quantile(d$si10, 0.75)),
            .groups = "drop") %>%
  left_join(pl %>% group_by(rq) %>% summarise(risk_med = median(risk), risk_min = min(risk), risk_max = max(risk), .groups = "drop"), by = "rq") %>%
  mutate(ir1000 = 1000 * events / pdays,
         HR = exp(b), lo = exp(b - 1.96 * sqrt(diag(V))), hi = exp(b + 1.96 * sqrt(diag(V))))

# ====================== 3. Absolute scale: 7-day risk difference (P75 vs P25 SI) ======================
q <- quantile(pan$si10, c(.25, .75)); lnm <- median(pan$log_n)
cat("Patient-day SI P25 / P75:", round(q / 10, 3), "; median log_n =", round(lnm, 3), "\n")
dfm <- as.formula(paste("event ~ ns(day, 3) + si10 * rq + log_n +", cov_f))
base <- pl %>% select(subject_id, rq, all_of(COV))
# Helper reused across original dataset and 500 bootstrap resamples
ard_once <- function(dat, b0) {
  g <- suppressWarnings(glm(dfm, family = binomial, data = dat))
  nd <- b0 %>% mutate(pid = row_number()) %>% crossing(day = 1:7, si10 = unname(q)) %>% mutate(log_n = lnm)
  nd$h <- predict(g, newdata = nd, type = "response")
  nd %>% group_by(rq, si10, pid) %>% summarise(r = 1 - prod(1 - h), .groups = "drop") %>%   # Individual 7-day cumulative risk
    group_by(rq, si10) %>% summarise(risk = mean(r), .groups = "drop") %>%
    pivot_wider(names_from = si10, values_from = risk) %>% setNames(c("rq", "risk_p25", "risk_p75")) %>%
    mutate(ARD = risk_p75 - risk_p25)
}
est <- ard_once(d, base)
print(as.data.frame(est %>% mutate(across(where(is.double), ~ signif(.x, 3)))))

ids <- unique(d$subject_id); rows_by_id <- split(seq_len(nrow(d)), d$subject_id)
RNGkind("L'Ecuyer-CMRG"); set.seed(2026)
bt <- mclapply(1:500, function(r) {                                                         # 500 patient-clustered bootstrap replicates
  sid <- sample(ids, replace = TRUE)
  db <- d[unlist(rows_by_id[as.character(sid)], use.names = FALSE), ]
  ard_once(db, base[match(sid, base$subject_id), ]) %>% mutate(rep = r)
}, mc.cores = 8, mc.set.seed = TRUE)
ok <- sapply(bt, is.data.frame); cat("Successful bootstrap replicates:", sum(ok), "/ 500\n")
boot <- bind_rows(bt[ok])
ci <- boot %>% group_by(rq) %>% summarise(ARD_lo = quantile(ARD, 0.025), ARD_hi = quantile(ARD, 0.975), .groups = "drop")

strata <- strata %>% left_join(est, by = "rq") %>% left_join(ci, by = "rq") %>%
  mutate(across(c(ARD, ARD_lo, ARD_hi), ~ 1000 * .x, .names = "{.col}_1000"))
tests <- tibble(p_het = p_het, p_trend = sc[["Pr(>|z|)"]], hr_ratio_per_sd = exp(sc[["coef"]]),
                auc = auc_ci[2], auc_lo = auc_ci[1], auc_hi = auc_ci[3], cal_int = unname(cal_int), cal_slope = unname(cal_slp),
                si_p25 = unname(q[1]) / 10, si_p75 = unname(q[2]) / 10, n_boot = sum(ok), n = nrow(pl), events = sum(pl$yy))

print(as.data.frame(strata %>% transmute(rq, n, events, risk_med = signif(risk_med, 3), ir1000 = round(ir1000, 2),
                                         HR = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi),
                                         risk_p25_pct = round(100 * risk_p25, 2), risk_p75_pct = round(100 * risk_p75, 2),
                                         ARD_1000 = sprintf("%.1f (%.1f-%.1f)", ARD_1000, ARD_lo_1000, ARD_hi_1000),
                                         pd_le_p25 = round(pd_le_p25, 2), pd_ge_p75 = round(pd_ge_p75, 2))))
print(as.data.frame(tests %>% mutate(across(everything(), ~ signif(.x, 3)))))

write_csv(pl %>% select(subject_id, yy, lp, risk, rq), paste0(OUT, "A21_risk.csv.gz"))
write_csv(strata, paste0(RES, "A21_risk_strata.csv"))
write_csv(tests, paste0(RES, "A21_risk_tests.csv"))
write_csv(calib, paste0(RES, "A21_risk_calib.csv"))
write_csv(coefs, paste0(RES, "A21_risk_coef.csv"))
write_csv(boot, paste0(RES, "A21_risk_boot.csv"))
cat("Saved A21_* outputs; elapsed:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
