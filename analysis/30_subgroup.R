# 30_subgroup.R: Prespecified subgroup interaction analyses for unplanned ICU admission (Fig. 2)
# Adds SI x subgroup product interaction terms one at a time in Model 3 time-dependent cause-specific Cox models
# Evaluates 10 strata with patient-clustered robust Wald interaction tests (Bonferroni threshold P < 0.005)
# Output: results/A19_subgroup.csv
# Usage: R_PROFILE=/dev/null Rscript analysis/30_subgroup.R > logs/A19.log 2>&1
source("00_common.R")
cvu <- read_csv(paste0(OUT, "cov.csv.gz"), show_col_types = FALSE)                                # Unstandardized post-imputation baseline covariates
anes_med <- median(cvu$anes_h)
sgv <- cvu %>% transmute(subject_id, sg_age = age65, sg_male = male, sg_bmi = as.integer(bmi >= 25), sg_emop = emop, sg_asa = asa3plus,
                         sg_anes = as.integer(anes_h > anes_med), sg_anemia = anemia, sg_malig = malig,
                         sg_site = factor(site, levels = c("HPB", "LowerGI", "UpperGI")), sg_bb = bblock)
d <- pan %>% left_join(sgv, by = "subject_id")
cat("Median anesthesia duration:", round(anes_med, 2), "h\n")

lab <- tribble(~v, ~var_lab, ~lv0, ~lv1,
  "sg_age", "Age", "<65 years", ">=65 years",
  "sg_male", "Sex", "Female", "Male",
  "sg_bmi", "BMI", "<25 kg/m2", ">=25 kg/m2",
  "sg_emop", "Emergency surgery", "No", "Yes",
  "sg_asa", "ASA physical status", "I-II", ">=III",
  "sg_anes", "Anesthesia duration", sprintf("<=%.1f h", anes_med), sprintf(">%.1f h", anes_med),
  "sg_anemia", "Preoperative anemia", "No", "Yes",
  "sg_malig", "Malignancy", "No", "Yes",
  "sg_bb", "Preoperative beta-blocker", "No", "Yes")
in_cov <- c(sg_male = "male", sg_emop = "emop", sg_asa = "asa3plus")                              # Already present as main effects in Model 3

# Binary subgroup variables
res_bin <- bind_rows(lapply(lab$v, function(v) {
  dv <- d %>% mutate(m = .data[[v]], si_m = si10 * m)
  f <- paste("Surv(tstart, tstop, event) ~ si10 + si_m + log_n +", cov_f, if (!v %in% names(in_cov)) "+ m")
  cx <- coxph(as.formula(f), data = dv, cluster = subject_id)
  b <- coef(cx)[c("si10", "si_m")]; V <- vcov(cx)[c("si10", "si_m"), c("si10", "si_m")]          # Robust covariance matrix
  est <- c(b[1], b[1] + b[2]); se <- sqrt(c(V[1, 1], V[1, 1] + V[2, 2] + 2 * V[1, 2]))
  pt <- dv %>% group_by(subject_id) %>% summarise(m = first(m), ev = max(event), .groups = "drop")
  tibble(v, level = c(0, 1), n = as.vector(table(factor(pt$m, levels = 0:1))), events = as.vector(tapply(pt$ev, factor(pt$m, levels = 0:1), sum)),
         HR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se), p_int = 2 * pnorm(-abs(b[2] / sqrt(V[2, 2]))))
}))

# Three-level surgical site subgroup (reference: hepatobiliary-pancreatic)
ds <- d %>% mutate(si_low = si10 * (sg_site == "LowerGI"), si_up = si10 * (sg_site == "UpperGI"))
cs <- coxph(as.formula(paste("Surv(tstart, tstop, event) ~ si10 + si_low + si_up + sg_site + log_n +", cov_f)), data = ds, cluster = subject_id)
b <- coef(cs)[c("si10", "si_low", "si_up")]; V <- vcov(cs)[names(b), names(b)]
L <- rbind(c(1, 0, 0), c(1, 1, 0), c(1, 0, 1)); est <- as.vector(L %*% b); se <- sqrt(diag(L %*% V %*% t(L)))
p_site <- pchisq(as.numeric(t(b[2:3]) %*% solve(V[2:3, 2:3]) %*% b[2:3]), df = 2, lower.tail = FALSE)   # 2-df robust Wald test
pts <- ds %>% group_by(subject_id) %>% summarise(s = first(sg_site), ev = max(event), .groups = "drop")
res_site <- tibble(v = "sg_site", level = 1:3, n = as.vector(table(pts$s)), events = as.vector(tapply(pts$ev, pts$s, sum)),
                   HR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se), p_int = p_site)

# Overall Model 3 estimate
co <- coxph(as.formula(paste("Surv(tstart, tstop, event) ~ si10 + log_n +", cov_f)), data = d, cluster = subject_id)
so <- summary(co)$coefficients["si10", ]
overall <- tibble(v = "overall", level = NA, n = n_distinct(d$subject_id), events = sum(d$event),
                  HR = exp(so[["coef"]]), lo = exp(so[["coef"]] - 1.96 * so[["robust se"]]), hi = exp(so[["coef"]] + 1.96 * so[["robust se"]]), p_int = NA)

site_lab <- tibble(v = "sg_site", var_lab = "Surgical site", lv = c("Hepatobiliary-pancreatic", "Lower gastrointestinal", "Upper gastrointestinal"), level = 1:3)
res <- bind_rows(
  overall %>% mutate(var_lab = "All patients", lv = NA_character_),
  res_bin %>% left_join(lab, by = "v") %>% mutate(lv = ifelse(level == 0, lv0, lv1)) %>% select(-lv0, -lv1),
  res_site %>% left_join(site_lab, by = c("v", "level"))) %>%
  mutate(var_lab = factor(var_lab, levels = c("All patients", lab$var_lab[1:8], "Surgical site", lab$var_lab[9]))) %>% arrange(var_lab, level)
print(as.data.frame(res %>% transmute(var_lab, lv, n, events, est = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi), p_int = signif(p_int, 2))))
write_csv(res, paste0(RES, "A19_subgroup.csv"))
