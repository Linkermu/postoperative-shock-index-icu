# 14_dynpred_reop.R: Dynamic 7-day individual abdominal reoperation risk predictions from Model 3 Bayesian joint model (Fig. S3b)
# Same candidate selection rule and dynamic prediction workflow as 13_dynpred_icu.R, applied to A12_jm_reop_m3_value.rds
# Outputs: results/A17_dynpred_long.csv, results/A17_dynpred_event.csv, results/A17_candidates.csv
# Usage: R_PROFILE=/dev/null OMP_NUM_THREADS=1 Rscript analysis/14_dynpred_reop.R > logs/A17.log 2>&1
source("00_common.R")
suppressPackageStartupMessages({ library(nlme); library(JMbayes2) })
jf <- readRDS(paste0(RES, "A12_jm_reop_m3_value.rds"))
sec <- read_csv(paste0(OUT, "sec_outcomes.csv.gz"), show_col_types = FALSE)
daily <- read_csv(paste0(OUT, "daily.csv.gz"), show_col_types = FALSE)

sv <- coh %>% filter(subject_id %in% pan$subject_id) %>% inner_join(cov, by = "subject_id") %>% left_join(sec, by = "subject_id") %>%
  mutate(status = recode(reop_status, compete = "leave", censor30 = "censored"), Time = reop_time - 1) %>% filter(!is.na(status))
lg <- daily %>% filter(!is.na(si_median)) %>% inner_join(sv %>% select(subject_id, Time), by = "subject_id") %>%
  mutate(time = d, si10 = si_median * 10) %>% filter(time < Time) %>% rename(id = subject_id) %>% arrange(id, time)
si_c <- mean(lg$si10); lg <- lg %>% mutate(si10 = si10 - si_c)
sv <- sv %>% rename(id = subject_id) %>% filter(id %in% lg$id)
svCR <- crisk_setup(as.data.frame(sv), statusVar = "status", censLevel = "censored", nameStrata = "CR")
cat("Data:", nrow(sv), "patients,", sum(sv$status == "event"), "reoperations, centered si10 mean =", round(si_c, 3), "\n")

# Dynamic competing-risks prediction for one patient at landmark time s
pred_one <- function(pid, s, times) {
  NDL <- lg %>% filter(id == pid, time <= s) %>% as.data.frame()
  NDE <- svCR %>% filter(id == pid) %>% mutate(Time = s, status2 = 0, si10 = last(NDL$si10), time = s)
  map <- setNames(as.character(NDE$CR), levels(svCR$CR))                                     # Map _strata labels back to competing causes
  pe <- predict(jf, newdata = list(newdataL = NDL, newdataE = NDE), process = "event", return_newdata = TRUE, times = times)
  list(NDL = NDL, NDE = NDE, map = map,
       ev = as.data.frame(pe) %>% transmute(s, time = Time, cause = map[`_strata`], cif = pred_CIF, lo = low_CIF, hi = upp_CIF))
}

# ---------- Candidate screening ----------
cand <- lg %>% filter(time <= 3) %>% group_by(id) %>% filter(n() == 4) %>% ungroup() %>% distinct(id) %>%
  inner_join(sv %>% select(id, Time, status), by = "id") %>% filter(status == "event", Time > 3, Time <= 8)
cat("Eligible candidates (reoperation on days 4-9 with complete day 0-3 SI):", nrow(cand), "\n")
cand <- cand %>% mutate(cif48 = sapply(id, function(p) with(pred_one(p, 1, c(1, 8))$ev, cif[cause == "event" & time == 8])),
                        cif96 = sapply(id, function(p) with(pred_one(p, 3, c(3, 10))$ev, cif[cause == "event" & time == 10])),
                        rise = cif96 - cif48) %>% arrange(desc(rise))
print(as.data.frame(cand %>% mutate(across(c(cif48, cif96, rise), ~ round(100 * .x, 2)), Time = round(Time + 1, 2))))
write_csv(cand, paste0(RES, "A17_candidates.csv"))
pid <- cand$id[1]; t_ev <- cand$Time[1] + 1                                                  # Observed reoperation time (postoperative days)
cat("Illustrative patient", pid, "; reoperation at day", round(t_ev, 2), "; day 0-3 SI:",
    round((lg$si10[lg$id == pid & lg$time <= 3] + si_c) / 10, 3), "\n")

# ---------- Updated predictions at 48, 72, and 96 h ----------
res <- lapply(1:3, function(s) {
  p <- pred_one(pid, s, seq(s, s + 7, by = 0.1))
  pl <- predict(jf, newdata = list(newdataL = p$NDL, newdataE = p$NDE), return_newdata = TRUE, times = seq(s, s + 7, by = 0.1))
  up <- predict(jf, newdata = list(newdataL = p$NDL %>% mutate(si10 = si10 + 2), newdataE = p$NDE %>% mutate(si10 = si10 + 2)),
                process = "event", return_newdata = TRUE, times = c(s, s + 7))
  up <- as.data.frame(up) %>% filter(Time == s + 7) %>% transmute(cause = p$map[`_strata`], cif2 = pred_CIF) %>% filter(cause == "event") %>% pull(cif2)
  stopifnot(up > p$ev$cif[p$ev$cause == "event" & abs(p$ev$time - (s + 7)) < 1e-8])           # Monotonicity check: higher SI increases reoperation risk
  list(long = pl$newdata %>% transmute(s, time, obs = (si10 + si_c) / 10, fit = (pred_si10 + si_c) / 10,
                                       lo = (low_si10 + si_c) / 10, hi = (upp_si10 + si_c) / 10), event = p$ev)
})
long <- bind_rows(lapply(res, `[[`, "long")) %>% mutate(id = pid); event <- bind_rows(lapply(res, `[[`, "event")) %>% mutate(id = pid)
write_csv(long, paste0(RES, "A17_dynpred_long.csv")); write_csv(event, paste0(RES, "A17_dynpred_event.csv"))
cat("\nPredicted 7-day cumulative incidence of abdominal reoperation (%):\n")
print(as.data.frame(event %>% filter(cause == "event", abs(time - (s + 7)) < 1e-8) %>% mutate(across(c(cif, lo, hi), ~ round(100 * .x, 2)))))
