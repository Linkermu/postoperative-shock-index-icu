# 40_sens_exposure_forms.R: Sensitivity analysis 1 - alternative previous-day SI definitions for unplanned ICU admission (Table S7)
# Evaluates daily mean, maximum, last reading, measured-days-only median, cumulative mean, and categorized SI (<0.70, 0.70-0.99, >=1.00)
# Output: results/A20_exposure_forms.csv
# Usage: R_PROFILE=/dev/null Rscript analysis/40_sens_exposure_forms.R > logs/A20.log 2>&1
source("00_common.R")

d <- pan %>% mutate(e_main = si * 10, e_mean = si_mean1 * 10, e_max = si_max1 * 10, e_last = si_last1 * 10, e_raw = si_raw1 * 10, e_run = run_mean * 10,
                    e_cat = cut(si, c(-Inf, 0.7, 1.0, Inf), right = FALSE, labels = c("<0.70", "0.70-0.99", ">=1.00")))
flab <- c(e_main = "Daily median (main analysis)", e_mean = "a. Daily mean", e_max = "b. Daily maximum", e_last = "c. Last reading of the day",
          e_raw = "d. Daily median, measured days only", e_run = "e. Cumulative mean up to the previous day")
fm <- c(`Model 1` = "", `Model 2` = paste("+ log_n +", covr_f), `Model 3` = paste("+ log_n +", cov_f))
rob <- function(cx, r) { s <- summary(cx)$coefficients[r, , drop = FALSE]                   # Extract robust HR, 95% CI, and P value
  tibble(term = r, HR = exp(s[, "coef"]), lo = exp(s[, "coef"] - 1.96 * s[, "robust se"]), hi = exp(s[, "coef"] + 1.96 * s[, "robust se"]), p = s[, "Pr(>|z|)"]) }

res_c <- bind_rows(lapply(names(fm), function(m) bind_rows(lapply(names(flab), function(v) {
  dv <- d %>% filter(!is.na(.data[[v]]))
  cx <- coxph(as.formula(paste("Surv(tstart, tstop, event) ~", v, fm[[m]])), data = dv, cluster = subject_id)
  rob(cx, v) %>% mutate(model = m, form = v, label = flab[[v]], events = sum(dv$event), pdays = sum(dv$tstop - dv$tstart))
}))))
res_f <- bind_rows(lapply(names(fm), function(m) {
  cx <- coxph(as.formula(paste("Surv(tstart, tstop, event) ~ e_cat", fm[[m]])), data = d, cluster = subject_id)
  ct <- d %>% group_by(e_cat) %>% summarise(events = sum(event), pdays = sum(tstop - tstart), .groups = "drop")
  bind_rows(tibble(term = "e_cat<0.70", HR = 1, lo = NA, hi = NA, p = NA), rob(cx, c("e_cat0.70-0.99", "e_cat>=1.00"))) %>%
    mutate(model = m, form = "e_cat", label = sub("e_cat", "", term), events = ct$events, pdays = ct$pdays)
}))
res <- bind_rows(res_c, res_f)
print(as.data.frame(res %>% transmute(model, label, events, pdays = round(pdays), est = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi), p = signif(p, 2))))
write_csv(res, paste0(RES, "A20_exposure_forms.csv"))
