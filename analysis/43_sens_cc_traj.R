# 43_sens_cc_traj.R: Sensitivity analysis 2c - complete-case landmark trajectory Cox models (Table S10)
# Applies full-cohort SI-only trajectory assignments to landmark patients with complete pre-imputation data on all 21 Model 3 covariates
# Outputs: results/S44_cc_traj_hr.csv, results/S44_cc_traj_counts.csv
# Usage: R_PROFILE=/dev/null Rscript analysis/43_sens_cc_traj.R > logs/44.log 2>&1
source("00_common.R")
cls <- read_csv(paste0(OUT, "A9_class.csv.gz"), show_col_types = FALSE)
sec <- read_csv(paste0(OUT, "sec_outcomes.csv.gz"), show_col_types = FALSE)
raw <- read_csv(paste0(OUT, "cov_raw.csv.gz"), show_col_types = FALSE)
cc_id <- raw %>% filter(if_all(all_of(COV), ~ !is.na(.x))) %>% pull(subject_id)

lm4 <- coh %>% filter(subject_id %in% pan$subject_id, t_exit > 4) %>% inner_join(cls %>% select(subject_id, G), by = "subject_id") %>%
  left_join(cov, by = "subject_id") %>% left_join(sec, by = "subject_id") %>% mutate(G = factor(G, levels = paste0("G", 1:4)))
cat("Landmark cohort:", nrow(lm4), "patients; complete cases:", sum(lm4$subject_id %in% cc_id), "\n")
lm4 <- lm4 %>% filter(subject_id %in% cc_id)

dl <- list(
  icu  = lm4 %>% mutate(time = t_exit - 4, st = recode(status, icu = "event")),
  reop = lm4 %>% filter(!(reop_status == "event" & reop_time <= 4)) %>% mutate(time = reop_time - 4, st = reop_status),
  aki  = lm4 %>% filter(!is.na(aki_status), !(aki_status == "event" & aki_time <= 4)) %>% mutate(time = aki_time - 4, st = aki_status))
cnt <- bind_rows(lapply(names(dl), function(o) dl[[o]] %>% group_by(G) %>% summarise(n = n(), events = sum(st == "event"), pdays = sum(time), .groups = "drop") %>% mutate(outcome = o)))
print(as.data.frame(cnt))

fm <- list(`Model 1` = "G", `Model 2` = paste("G +", covr_f), `Model 3` = paste("G +", cov_f))
hr <- bind_rows(lapply(names(dl), function(o) bind_rows(lapply(names(fm), function(m) {
  s <- summary(coxph(as.formula(paste("Surv(time, st == 'event') ~", fm[[m]])), data = dl[[o]]))$coefficients; r <- grep("^G", rownames(s))
  tibble(outcome = o, model = m, G = sub("^G", "", rownames(s)[r]), HR = exp(s[r, "coef"]), lo = exp(s[r, "coef"] - 1.96 * s[r, "se(coef)"]),
         hi = exp(s[r, "coef"] + 1.96 * s[r, "se(coef)"]), p = s[r, "Pr(>|z|)"])
}))))
main <- read_csv(paste0(RES, "A13_traj_hr.csv"), show_col_types = FALSE) %>% filter(method == "max posterior", grepl("vs G1$", term)) %>%
  transmute(outcome, model, G = sub(" vs G1", "", term), main = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi))
print(as.data.frame(hr %>% left_join(main, by = c("outcome", "model", "G")) %>%
                      transmute(outcome, model, G, cc = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi), p = signif(p, 2), main)))
write_csv(hr, paste0(RES, "S44_cc_traj_hr.csv")); write_csv(cnt, paste0(RES, "S44_cc_traj_counts.csv"))
