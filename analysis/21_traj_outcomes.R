# 21_traj_outcomes.R: Early SI trajectory groups (G1-G4) and 30-day outcomes after 96-h landmark (Table 3, Fig. S5)
# Fits cause-specific Cox Models 1-3 (modal class and posterior-probability weighted Model 3) and Aalen-Johansen cumulative incidences
# Secondary outcome analyses exclude patients who experienced that outcome before the 96-h landmark
# Usage: R_PROFILE=/dev/null Rscript analysis/21_traj_outcomes.R > logs/A13.log 2>&1
source("00_common.R")
cls <- read_csv(paste0(OUT, "A9_class.csv.gz"), show_col_types = FALSE)
sec <- read_csv(paste0(OUT, "sec_outcomes.csv.gz"), show_col_types = FALSE)

lm4 <- coh %>% filter(subject_id %in% pan$subject_id, t_exit > 4) %>% inner_join(cls %>% select(subject_id, G, starts_with("prob_C")), by = "subject_id") %>%
  left_join(cov, by = "subject_id") %>% left_join(sec, by = "subject_id") %>% mutate(G = factor(G, levels = paste0("G", 1:4)))
cat("Landmark cohort:", nrow(lm4), "patients\n")

# Outcome-specific landmark datasets: time = days since 96-h landmark, st = event / compete / censor30
dl <- list(
  icu  = lm4 %>% mutate(time = t_exit - 4, st = recode(status, icu = "event")),
  reop = lm4 %>% filter(!(reop_status == "event" & reop_time <= 4)) %>% mutate(time = reop_time - 4, st = reop_status),
  aki  = lm4 %>% filter(!is.na(aki_status), !(aki_status == "event" & aki_time <= 4)) %>% mutate(time = aki_time - 4, st = aki_status))
cat("Excluded due to pre-landmark event: reoperation =", nrow(lm4) - nrow(dl$reop), "; AKI =", sum(!is.na(lm4$aki_status)) - nrow(dl$aki),
    "(plus AKI-ineligible =", sum(is.na(lm4$aki_status)), ")\n")
cnt <- bind_rows(lapply(names(dl), function(o) dl[[o]] %>% group_by(G) %>% summarise(n = n(), events = sum(st == "event"), pdays = sum(time), .groups = "drop") %>% mutate(outcome = o)))
print(as.data.frame(cnt))

fm <- list(`Model 1` = "G", `Model 2` = paste("G +", covr_f), `Model 3` = paste("G +", cov_f))
ext <- function(cx, lab_ref) {                                                                 # Extract group HRs, 95% CIs, and P values
  s <- summary(cx)$coefficients; r <- grep("^G", rownames(s)); se <- if ("robust se" %in% colnames(s)) s[r, "robust se"] else s[r, "se(coef)"]
  tibble(term = paste(sub("^G", "", rownames(s)[r]), "vs", lab_ref), HR = exp(s[r, "coef"]), lo = exp(s[r, "coef"] - 1.96 * se),
         hi = exp(s[r, "coef"] + 1.96 * se), p = s[r, ncol(s)])
}
hr <- bind_rows(lapply(names(dl), function(o) bind_rows(lapply(names(fm), function(m) {
  d <- dl[[o]]
  a <- ext(coxph(as.formula(paste("Surv(time, st == 'event') ~", fm[[m]])), data = d), "G1")
  b <- ext(coxph(as.formula(paste("Surv(time, st == 'event') ~", fm[[m]])), data = d %>% mutate(G = relevel(G, ref = "G3"))), "G3") %>% filter(term == "G4 vs G3")
  bind_rows(a, b) %>% mutate(outcome = o, model = m, method = "max posterior")
}))))
# Posterior-probability weighted Model 3 with patient-clustered robust SEs
ppw <- bind_rows(lapply(names(dl), function(o) {
  dw <- dl[[o]] %>% transmute(subject_id, time, st, across(all_of(COV)), G1 = prob_C1 + prob_C2, G2 = prob_C4, G3 = prob_C3, G4 = prob_C5) %>%
    pivot_longer(G1:G4, names_to = "G", values_to = "w") %>% mutate(G = factor(G, levels = paste0("G", 1:4)))
  ext(coxph(as.formula(paste("Surv(time, st == 'event') ~", fm[["Model 3"]])), data = dw, weights = w, cluster = subject_id), "G1") %>%
    mutate(outcome = o, model = "Model 3", method = "posterior-weighted")
}))
hr <- bind_rows(hr, ppw)
print(as.data.frame(hr %>% mutate(est = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi), p = signif(p, 2)) %>% select(outcome, method, model, term, est, p)))
write_csv(hr, paste0(RES, "A13_traj_hr.csv")); write_csv(cnt, paste0(RES, "A13_traj_counts.csv"))

# Aalen-Johansen cumulative incidences from 96-h landmark through day 30
cif <- bind_rows(lapply(names(dl), function(o) {
  d <- dl[[o]] %>% mutate(ev = factor(st, levels = c("censor30", "event", "compete")))
  aj <- survfit(Surv(time, ev) ~ G, data = d); j <- which(aj$states == "event")
  tibble(outcome = o, G = sub("G=", "", rep(names(aj$strata), aj$strata)), time = aj$time, cif = aj$pstate[, j], lo = aj$lower[, j], hi = aj$upper[, j])
}))
write_csv(cif, paste0(RES, "A13_traj_cif.csv"))
cat("\nDay-30 cumulative incidence (26 days post-landmark, %):\n")
print(as.data.frame(cif %>% group_by(outcome, G) %>% slice_tail(n = 1) %>% mutate(across(c(cif, lo, hi), ~ round(100 * .x, 2)))))
