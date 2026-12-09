# 44_sens_ps_ato.R: Sensitivity analysis 3 - overlap-weighted propensity score analysis of day 0 SI >= 0.70 vs < 0.70 (Table S11, Fig. S7)
# Estimates ATO overlap weights from a logistic propensity score model containing all 21 Model 3 covariates (WeightIt + cobalt balance check)
# Follow-up starts at 24 h post-surgery across all 3 outcomes; reports unadjusted, multivariable Model 3, and overlap-weighted Cox HRs
# Outputs: results/ps_ato_hr.csv, results/ps_ato_balance.csv, results/ps_ato_counts.csv, results/ps_ato_ess.csv, results/ps_ato_weightit.rds
# Usage: R_PROFILE=/dev/null Rscript analysis/44_sens_ps_ato.R > logs/44_ps.log 2>&1
source("00_common.R")
suppressPackageStartupMessages({ library(WeightIt); library(cobalt) })
daily <- read_csv(paste0(OUT, "daily.csv.gz"), show_col_types = FALSE)
sec <- read_csv(paste0(OUT, "sec_outcomes.csv.gz"), show_col_types = FALSE)
d0 <- daily %>% filter(d == 0, !is.na(si_median)) %>% select(subject_id, si0 = si_median)
ps <- coh %>% filter(subject_id %in% pan$subject_id) %>% inner_join(d0, by = "subject_id") %>%
  inner_join(cov, by = "subject_id") %>% left_join(sec, by = "subject_id") %>%
  mutate(expo = as.integer(si0 >= 0.7))
cat("Patients with day 0 SI:", nrow(ps), "; SI >= 0.70:", sum(ps$expo), "\n")

# Propensity score and ATO overlap weights
wo <- weightit(as.formula(paste("expo ~", cov_f)), data = ps, method = "glm", estimand = "ATO")
ps$w <- wo$weights
print(summary(wo))
bt <- bal.tab(wo, un = TRUE, binary = "std", continuous = "std")
bal <- as_tibble(bt$Balance, rownames = "var") %>% transmute(var, smd_un = Diff.Un, smd_w = Diff.Adj)
cat("Max |SMD| before weighting:", round(max(abs(bal$smd_un)), 3), "; after weighting:", signif(max(abs(bal$smd_w)), 2), "\n")
ess <- tibble(group = c("<0.70", ">=0.70"), ess = c(sum(ps$w[ps$expo == 0])^2 / sum(ps$w[ps$expo == 0]^2), sum(ps$w[ps$expo == 1])^2 / sum(ps$w[ps$expo == 1]^2)))
print(ess)
write_csv(bal, paste0(RES, "ps_ato_balance.csv"))
saveRDS(wo, paste0(RES, "ps_ato_weightit.rds"))                                              # Save weightit object for balance/overlap diagnostics

# Three outcomes with follow-up starting at 24 h (time = event time - 1)
dl <- list(icu  = ps %>% mutate(time = t_exit - 1, ev = as.integer(status == "icu")),
           reop = ps %>% mutate(time = reop_time - 1, ev = as.integer(reop_status == "event")),
           aki  = ps %>% filter(!is.na(aki_status)) %>% mutate(time = aki_time - 1, ev = as.integer(aki_status == "event")))
dl <- lapply(dl, function(d) d %>% filter(time > 0))
cnt <- bind_rows(lapply(names(dl), function(o) dl[[o]] %>% group_by(expo) %>%
  summarise(n = n(), events = sum(ev), pdays = sum(time), .groups = "drop") %>% mutate(outcome = o)))
print(as.data.frame(cnt))
hr1 <- function(cx, method, o) { s <- summary(cx)$coefficients["expo", , drop = FALSE]; se <- if ("robust se" %in% colnames(s)) s[, "robust se"] else s[, "se(coef)"]
  tibble(outcome = o, method, HR = exp(s[, "coef"]), lo = exp(s[, "coef"] - 1.96 * se), hi = exp(s[, "coef"] + 1.96 * se), p = s[, ncol(s)]) }
hr <- bind_rows(lapply(names(dl), function(o) {
  d <- dl[[o]]
  bind_rows(hr1(coxph(Surv(time, ev) ~ expo, data = d), "Unadjusted", o),
            hr1(coxph(as.formula(paste("Surv(time, ev) ~ expo +", cov_f)), data = d), "Multivariable (Model 3)", o),
            hr1(coxph(Surv(time, ev) ~ expo, data = d, weights = w, robust = TRUE), "Overlap-weighted (ATO)", o))
}))
print(as.data.frame(hr %>% mutate(est = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi), p = signif(p, 2)) %>% select(outcome, method, est, p)))
write_csv(hr, paste0(RES, "ps_ato_hr.csv")); write_csv(cnt, paste0(RES, "ps_ato_counts.csv"))
write_csv(ess, paste0(RES, "ps_ato_ess.csv"))
