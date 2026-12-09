# 42_sens_cc_jm.R: Sensitivity analysis 2b - complete-case Bayesian joint longitudinal-survival models (Table S9)
# Restricts cohort to complete cases across all 21 Model 3 covariates (3 chains x 3,000 iterations, 500 burn-in, no thinning)
# Args: <outcome: icu|reop|aki> <model: m1|m2|m3>
# Output: results/A25b_jm_cc_<outcome>_<model>.csv
# Usage: invoked sequentially via analysis/42_sens_cc_jm_queue.sh
source("00_common.R")
suppressPackageStartupMessages({ library(nlme); library(JMbayes2) })
arg <- commandArgs(trailingOnly = TRUE)
cf <- c(m1 = "1", m2 = covr_f, m3 = cov_f)[[arg[2]]]
tag <- paste(arg, collapse = "_")
sec <- read_csv(paste0(OUT, "sec_outcomes.csv.gz"), show_col_types = FALSE)
daily <- read_csv(paste0(OUT, "daily.csv.gz"), show_col_types = FALSE)
raw <- read_csv(paste0(OUT, "cov_raw.csv.gz"), show_col_types = FALSE)
cc_id <- raw %>% filter(if_all(all_of(COV), ~ !is.na(.x))) %>% pull(subject_id)

sv <- coh %>% filter(subject_id %in% pan$subject_id, subject_id %in% cc_id) %>% inner_join(cov, by = "subject_id") %>% left_join(sec, by = "subject_id")
sv <- if (arg[1] == "icu") {
  sv %>% mutate(status = recode(status, icu = "event", compete = "leave", censor30 = "censored"), Time = t_exit - 1)
} else {
  sv %>% mutate(status = recode(.data[[paste0(arg[1], "_status")]], compete = "leave", censor30 = "censored"),
                Time = .data[[paste0(arg[1], "_time")]] - 1) %>% filter(!is.na(status))
}
lg <- daily %>% filter(!is.na(si_median)) %>% inner_join(sv %>% select(subject_id, Time), by = "subject_id") %>%
  mutate(time = d, si10 = si_median * 10) %>% filter(time < Time) %>%
  rename(id = subject_id) %>% arrange(id, time)
si_c <- mean(lg$si10); lg <- lg %>% mutate(si10 = si10 - si_c)
sv <- sv %>% rename(id = subject_id) %>% filter(id %in% lg$id)
cat("Complete-case joint model", tag, ":", nrow(sv), "patients,", nrow(lg), "longitudinal rows\n"); print(table(sv$status))

fm  <- lme(si10 ~ ns(time, knots = c(2, 5), Boundary.knots = c(0, 29)), random = ~ time | id, data = lg,
           control = lmeControl(opt = "optim"))
svCR <- crisk_setup(as.data.frame(sv), statusVar = "status", censLevel = "censored", nameStrata = "CR")
cox  <- if (arg[2] == "m1") coxph(Surv(Time, status2) ~ strata(CR), data = svCR) else
  coxph(as.formula(paste("Surv(Time, status2) ~ (", cf, "):strata(CR)")), data = svCR)
t0 <- Sys.time()
jf <- jm(cox, fm, time_var = "time", functional_forms = list("si10" = ~ value(si10):CR),
         n_iter = 3000L, n_burnin = 500L, n_thin = 1L, n_chains = 3L, cores = 3L, seed = 2026L)
cat("Elapsed time:", format(Sys.time() - t0), "\n")
st <- jf$statistics
grp <- c("alphas", if (length(st$Mean$gammas) > 0) "gammas")
out <- bind_rows(lapply(grp, function(g) tibble(term = names(st$Mean[[g]]), Mean = st$Mean[[g]], `2.5%` = st$CI_low[[g]],
                                               `97.5%` = st$CI_upp[[g]], P = st$P[[g]], Rhat = st$Rhat[[g]][, 1]))) %>%
  mutate(HR = exp(Mean), lo = exp(`2.5%`), hi = exp(`97.5%`), outcome = arg[1], model = arg[2],
         n_pat = nrow(sv), events = sum(sv$status == "event"))
print(out %>% filter(grepl("si10", term)) %>% select(term, HR, lo, hi, P, Rhat))
write_csv(out, paste0(RES, "A25b_jm_cc_", tag, ".csv"))
cat("Saved A25b_jm_cc_", tag, "\n", sep = "")
