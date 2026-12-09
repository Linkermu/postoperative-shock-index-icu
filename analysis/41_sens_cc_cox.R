# 41_sens_cc_cox.R: Sensitivity analysis 2a - complete-case time-dependent cause-specific Cox models (Table S9)
# Restricts cohort to patients with complete pre-imputation data on all 21 Model 3 covariates (data/derived/cov_raw.csv.gz)
# Output: results/A25_cc_cox.csv
# Usage: R_PROFILE=/dev/null Rscript analysis/41_sens_cc_cox.R > logs/A25.log 2>&1
source("00_common.R")
sec <- read_csv(paste0(OUT, "sec_outcomes.csv.gz"), show_col_types = FALSE)
raw <- read_csv(paste0(OUT, "cov_raw.csv.gz"), show_col_types = FALSE)
cc_id <- raw %>% filter(subject_id %in% pan$subject_id) %>% filter(if_all(all_of(COV), ~ !is.na(.x))) %>% pull(subject_id)
cat("Total panel patients:", n_distinct(pan$subject_id), ", complete cases:", length(cc_id),
    "(excluded:", n_distinct(pan$subject_id) - length(cc_id), ")\n")
print(raw %>% filter(subject_id %in% pan$subject_id) %>% summarise(across(all_of(COV), ~ sum(is.na(.x)))) %>% pivot_longer(everything()) %>% filter(value > 0))

# Build counting-process panel for each outcome and restrict to complete cases
mk_pan <- function(tt, st) {
  pan %>% inner_join(tibble(subject_id = sec$subject_id, t_ev = tt, s_ev = st) %>% filter(!is.na(s_ev)), by = "subject_id") %>%
    filter(tstart < t_ev) %>%
    mutate(tstop = pmin(tstop, t_ev), event = as.integer(s_ev == "event" & tstop >= t_ev))
}
pans <- list(icu  = pan,
             reop = mk_pan(sec$reop_time, sec$reop_status),
             aki  = mk_pan(sec$aki_time, sec$aki_status))
pans <- lapply(pans, function(d) d %>% filter(subject_id %in% cc_id))
fm <- list(`Model 1` = "si10",
           `Model 2` = paste("si10 + log_n +", covr_f),
           `Model 3` = paste("si10 + log_n +", cov_f))
res <- bind_rows(lapply(names(pans), function(o) bind_rows(lapply(names(fm), function(m) {
  d <- pans[[o]]
  cx <- coxph(as.formula(paste("Surv(tstart, tstop, event) ~", fm[[m]])), data = d, cluster = subject_id)
  sc <- summary(cx)$coefficients
  tibble(outcome = o, model = m, n_pat = n_distinct(d$subject_id), events = sum(d$event), pdays = sum(d$tstop - d$tstart),
         HR = exp(sc["si10", "coef"]), lo = exp(sc["si10", "coef"] - 1.96 * sc["si10", "robust se"]),
         hi = exp(sc["si10", "coef"] + 1.96 * sc["si10", "robust se"]), p = sc["si10", "Pr(>|z|)"])
}))))
main <- read_csv(paste0(RES, "A10_cox.csv"), show_col_types = FALSE) %>% transmute(outcome, model, main = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi))
print(as.data.frame(res %>% left_join(main, by = c("outcome", "model")) %>%
                      transmute(outcome, model, n_pat, events, cc = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi), p = signif(p, 2), main)))
write_csv(res, paste0(RES, "A25_cc_cox.csv"))
