# 15_ph_rcs.R: Proportional hazards diagnostics (Fig. S1) and restricted cubic splines (Fig. S2)
# Model 3 time-dependent cause-specific Cox models for unplanned ICU admission, abdominal reoperation, and postoperative AKI
# PH diagnostics: scaled Schoenfeld residuals (cox.zph, Kaplan-Meier time transform) with natural spline smoothing (df = 4) and 95% CI
# RCS: 4 knots (5th/35th/65th/95th percentiles of SI), reference SI = 0.70, plotted over 1st-99th percentiles (rms::cph + robcov)
# Outputs: results/A18_zph_points.csv, A18_zph_smooth.csv, A18_zph_p.csv, A18_rcs_curve.csv, A18_rcs_p.csv, A18_si_hist.csv
# Usage: R_PROFILE=/dev/null OMP_NUM_THREADS=1 Rscript analysis/15_ph_rcs.R > logs/A18.log 2>&1
source("00_common.R")
suppressPackageStartupMessages({ library(rms) })
sec <- read_csv(paste0(OUT, "sec_outcomes.csv.gz"), show_col_types = FALSE)

# Build counting-process panel for each secondary outcome
mk_pan <- function(tt, st) {
  pan %>% inner_join(tibble(subject_id = sec$subject_id, t_ev = tt, s_ev = st) %>% filter(!is.na(s_ev)), by = "subject_id") %>%
    filter(tstart < t_ev) %>%
    mutate(tstop = pmin(tstop, t_ev), event = as.integer(s_ev == "event" & tstop >= t_ev))
}
pans <- list(icu  = pan,
             reop = mk_pan(sec$reop_time, sec$reop_status),
             aki  = mk_pan(sec$aki_time, sec$aki_status))
olab <- c(icu = "Unplanned ICU admission", reop = "Abdominal reoperation", aki = "Postoperative AKI")
f3 <- paste("Surv(tstart, tstop, event) ~ si10 + log_n +", cov_f)

# ====================== 1. Proportional hazards diagnostics (scaled Schoenfeld residuals) ======================
zph <- lapply(names(pans), function(o) {
  d <- pans[[o]]
  cx <- coxph(as.formula(f3), data = d, cluster = subject_id)
  zp <- cox.zph(cx)                                                                              # Default transform = "km"
  i <- which(colnames(zp$y) == "si10"); xx <- zp$x; yy <- zp$y[, i]
  px <- seq(min(xx), max(xx), length.out = 100)
  lmat <- ns(c(px, xx), df = 4, intercept = TRUE); pmat <- lmat[1:100, ]; xmat <- lmat[-(1:100), ]   # Smoothing and 95% CI matching plot.cox.zph
  qmat <- qr(xmat); bk <- backsolve(qmat$qr[1:4, 1:4], diag(4)); xtx <- bk %*% t(bk)
  seval <- as.vector(((pmat %*% xtx) * pmat) %*% rep(1, 4))
  yhat <- as.vector(pmat %*% qr.coef(qmat, yy)); ci <- 2 * sqrt(zp$var[i, i] * seval)
  list(pts = tibble(outcome = o, x = xx, time = zp$time, y = yy),
       sm  = tibble(outcome = o, x = px, fit = yhat, lo = yhat - ci, hi = yhat + ci),
       p   = tibble(outcome = o, events = sum(d$event), beta = coef(cx)[["si10"]], p_si = zp$table["si10", "p"], p_global = zp$table["GLOBAL", "p"]))
})
zpts <- bind_rows(lapply(zph, `[[`, "pts")); zsm <- bind_rows(lapply(zph, `[[`, "sm")); zp_p <- bind_rows(lapply(zph, `[[`, "p"))
cat("Proportional hazards tests (Model 3):\n"); print(as.data.frame(zp_p %>% mutate(across(c(beta, p_si, p_global), ~ signif(.x, 3)))))
write_csv(zpts, paste0(RES, "A18_zph_points.csv")); write_csv(zsm, paste0(RES, "A18_zph_smooth.csv")); write_csv(zp_p, paste0(RES, "A18_zph_p.csv"))

# ====================== 2. Restricted cubic splines (4 knots, reference SI = 0.70) ======================
rcs_res <- lapply(names(pans), function(o) {
  d <- pans[[o]] %>% select(subject_id, tstart, tstop, event, si10, log_n, all_of(COV))
  dd <<- datadist(d %>% select(si10, log_n, all_of(COV))); dd$limits["Adjust to", "si10"] <<- 7   # Reference SI = 0.70 (si10 = 7)
  options(datadist = "dd")
  fit <- robcov(cph(as.formula(sub("si10", "rcs(si10, 4)", f3)), data = d, x = TRUE, y = TRUE, surv = FALSE), cluster = d$subject_id)
  av <- anova(fit)
  q <- quantile(d$si10, c(.01, .99))
  pr <- Predict(fit, si10 = seq(q[1], q[2], length.out = 200), ref.zero = TRUE, fun = exp)
  list(curve = as_tibble(as.data.frame(pr)) %>% transmute(outcome = o, si = si10 / 10, HR = yhat, lo = lower, hi = upper),
       p = tibble(outcome = o, events = sum(d$event), knots_si = paste(round(attr(rcs(d$si10, 4), "parms") / 10, 3), collapse = ", "),
                  p_overall = av["si10", "P"], p_nonlinear = av[which(rownames(av) == " Nonlinear")[1], "P"]),
       hist = d %>% filter(si10 >= q[1], si10 <= q[2]) %>% count(si = round(si10 / 10, 2)) %>% mutate(outcome = o))
})
rc <- bind_rows(lapply(rcs_res, `[[`, "curve")); rp <- bind_rows(lapply(rcs_res, `[[`, "p")); hs <- bind_rows(lapply(rcs_res, `[[`, "hist"))
cat("\nRestricted cubic splines (Model 3, reference SI = 0.70):\n"); print(as.data.frame(rp %>% mutate(across(c(p_overall, p_nonlinear), ~ signif(.x, 3)))))
write_csv(rc, paste0(RES, "A18_rcs_curve.csv")); write_csv(rp, paste0(RES, "A18_rcs_p.csv")); write_csv(hs, paste0(RES, "A18_si_hist.csv"))
