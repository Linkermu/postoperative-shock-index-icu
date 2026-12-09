# 12_jm.R: Primary Bayesian joint longitudinal-survival models via JMbayes2 (Table 2)
# Longitudinal submodel: measured daily median SI (x10, centered), natural splines with internal knots at days 2 and 5, random intercept + linear slope
# Competing-risks cause-specific survival submodel starting on postoperative day 1 (3 chains x 12,000 iterations, 2,000 burn-in, thin = 5, seed = 2026)
# Args: <outcome: icu|reop|aki> <model: m1|m2|m3> <form: value|slope>
# Usage: R_PROFILE=/dev/null OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript analysis/12_jm.R icu m3 value > logs/A12_icu_m3_value.log 2>&1
source("00_common.R")
suppressPackageStartupMessages({ library(nlme); library(JMbayes2) })
arg <- commandArgs(trailingOnly = TRUE)
cf <- c(m1 = "1", m2 = covr_f, m3 = cov_f)[[arg[2]]]
tag <- paste(arg, collapse = "_")
sec <- read_csv(paste0(OUT, "sec_outcomes.csv.gz"), show_col_types = FALSE)
daily <- read_csv(paste0(OUT, "daily.csv.gz"), show_col_types = FALSE)

sv <- coh %>% filter(subject_id %in% pan$subject_id) %>% inner_join(cov, by = "subject_id") %>% left_join(sec, by = "subject_id")
sv <- if (arg[1] == "icu") {
  sv %>% mutate(status = recode(status, icu = "event", compete = "leave", censor30 = "censored"), Time = t_exit - 1)
} else {
  sv %>% mutate(status = recode(.data[[paste0(arg[1], "_status")]], compete = "leave", censor30 = "censored"),
                Time = .data[[paste0(arg[1], "_time")]] - 1) %>% filter(!is.na(status))     # Exclude AKI-ineligible patients
}
lg <- daily %>% filter(!is.na(si_median)) %>% inner_join(sv %>% select(subject_id, Time), by = "subject_id") %>%
  mutate(time = d, si10 = si_median * 10) %>% filter(time < Time) %>%                       # Retain measurements strictly before event/censoring
  rename(id = subject_id) %>% arrange(id, time)
si_c <- mean(lg$si10); lg <- lg %>% mutate(si10 = si10 - si_c)
sv <- sv %>% rename(id = subject_id) %>% filter(id %in% lg$id)
cat("Joint model", tag, ":", nrow(sv), "patients,", nrow(lg), "longitudinal rows, centered si10 mean =", round(si_c, 3), "\n"); print(table(sv$status))

fm  <- lme(si10 ~ ns(time, knots = c(2, 5), Boundary.knots = c(0, 29)), random = ~ time | id, data = lg,
           control = lmeControl(opt = "optim"))
svCR <- crisk_setup(as.data.frame(sv), statusVar = "status", censLevel = "censored", nameStrata = "CR")
cox  <- if (arg[2] == "m1") coxph(Surv(Time, status2) ~ strata(CR), data = svCR) else
  coxph(as.formula(paste("Surv(Time, status2) ~ (", cf, "):strata(CR)")), data = svCR)
ff <- if (arg[3] == "value") list("si10" = ~ value(si10):CR) else
  list("si10" = ~ value(si10):CR + slope(si10, eps = 1, direction = "back"):CR)
t0 <- Sys.time()
jf <- jm(cox, fm, time_var = "time", functional_forms = ff,
         n_iter = 12000L, n_burnin = 2000L, n_thin = 5L, n_chains = 3L, cores = 3L, seed = 2026L)
cat("Elapsed time:", format(Sys.time() - t0), "\n")
saveRDS(jf, paste0(RES, "A12_jm_", tag, ".rds"))
# Extract posterior summaries directly from jf$statistics (handles Model 1 without baseline survival covariates)
st <- jf$statistics
grp <- c("alphas", if (length(st$Mean$gammas) > 0) "gammas")
out <- bind_rows(lapply(grp, function(g) tibble(term = names(st$Mean[[g]]), Mean = st$Mean[[g]], `2.5%` = st$CI_low[[g]],
                                               `97.5%` = st$CI_upp[[g]], P = st$P[[g]], Rhat = st$Rhat[[g]][, 1]))) %>%
  mutate(HR = exp(Mean), lo = exp(`2.5%`), hi = exp(`97.5%`), outcome = arg[1], model = arg[2], form = arg[3],
         n_pat = nrow(sv), events = sum(sv$status == "event"))
cat("Max survival submodel R-hat:", round(max(out$Rhat), 3), "; parameters with R-hat > 1.1:\n"); print(out %>% filter(Rhat > 1.1) %>% select(term, Rhat))
print(out %>% filter(grepl("si10", term)) %>% select(term, HR, lo, hi, P, Rhat))
fit <- tryCatch(c(DIC = jf$fit_stats$conditional$DIC, WAIC = jf$fit_stats$conditional$WAIC, LPML = jf$fit_stats$conditional$LPML),
                error = function(e) c(DIC = NA, WAIC = NA, LPML = NA))
cat("Model fit statistics:\n"); print(fit)
write_csv(out %>% mutate(DIC = fit[["DIC"]], WAIC = fit[["WAIC"]], LPML = fit[["LPML"]]), paste0(RES, "A12_jm_", tag, ".csv"))
cat("Saved A12_jm_", tag, "\n", sep = "")
