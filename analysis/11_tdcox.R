# 11_tdcox.R: Time-dependent cause-specific Cox models (Table 2)
# Outcomes: unplanned ICU admission (primary), abdominal reoperation, postoperative AKI (Models 1-3)
# Exposure: 1-day lagged daily median SI (LOCF on unmeasured days), HR per 0.1-unit rise, patient-clustered robust SEs
# Model 1: SI alone; Model 2: SI + log(previous-day SI count + 1) + 6 demographic/surgical factors; Model 3: Model 2 + DM, HTN, 13 labs
# Also tests proportional hazards via scaled Schoenfeld residuals (cox.zph)
# Usage: R_PROFILE=/dev/null Rscript analysis/11_tdcox.R > logs/A10.log 2>&1
source("00_common.R")
sec <- read_csv(paste0(OUT, "sec_outcomes.csv.gz"), show_col_types = FALSE)

# Build counting-process panel for each secondary outcome, truncating at event or ward departure
mk_pan <- function(tt, st) {
  pan %>% inner_join(tibble(subject_id = sec$subject_id, t_ev = tt, s_ev = st) %>% filter(!is.na(s_ev)), by = "subject_id") %>%
    filter(tstart < t_ev) %>%
    mutate(tstop = pmin(tstop, t_ev), event = as.integer(s_ev == "event" & tstop >= t_ev))
}
pans <- list(icu  = pan,
             reop = mk_pan(sec$reop_time, sec$reop_status),
             aki  = mk_pan(sec$aki_time, sec$aki_status))
fm <- list(`Model 1` = "si10",
           `Model 2` = paste("si10 + log_n +", covr_f),
           `Model 3` = paste("si10 + log_n +", cov_f))

res <- bind_rows(lapply(names(pans), function(o) bind_rows(lapply(names(fm), function(m) {
  d <- pans[[o]]
  cx <- coxph(as.formula(paste("Surv(tstart, tstop, event) ~", fm[[m]])), data = d, cluster = subject_id)
  sc <- summary(cx)$coefficients
  zp <- cox.zph(cx)$table
  tibble(outcome = o, model = m, n_rows = nrow(d), n_pat = n_distinct(d$subject_id), events = sum(d$event), pdays = sum(d$tstop - d$tstart),
         HR = exp(sc["si10", "coef"]), lo = exp(sc["si10", "coef"] - 1.96 * sc["si10", "robust se"]),
         hi = exp(sc["si10", "coef"] + 1.96 * sc["si10", "robust se"]), p = sc["si10", "Pr(>|z|)"],
         ph_p_si = zp["si10", "p"], ph_p_global = zp["GLOBAL", "p"])
}))))
print(as.data.frame(res %>% mutate(est = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi), across(c(p, ph_p_si, ph_p_global), ~ signif(.x, 2))) %>%
                      select(outcome, model, n_pat, events, est, p, ph_p_si, ph_p_global)))
write_csv(res, paste0(RES, "A10_cox.csv"))
