# 20_traj_lcgm.R: 96-h landmark early postoperative SI latent class growth modeling and internal reproducibility (Tables S4-S5, Fig. S4)
# Cohort: patients remaining on general ward at 96 h with >= 1 measured daily median SI on postoperative days 0-3
# 1) Model selection: linear/quadratic time terms x 1-6 classes, 30 random starts (gridsearch); AIC, BIC, SABIC, min class %, AvePP, relative entropy
# 2) Starting-value sensitivity: refit all 12 candidate models with 5 random starts and compare log-likelihoods
# 3) Internal reproducibility: quadratic 5-class model across 5 repetitions of 5-fold cross-validation (25 splits), aligning classes by Euclidean distance
# Final 4 clinical trajectory groups: G1 = C1 + C2 (low), G2 = C4 (moderate rising), G3 = C3 (high-start declining), G4 = C5 (elevated persistent)
# Usage: R_PROFILE=/dev/null OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript analysis/20_traj_lcgm.R > logs/A9.log 2>&1
source("00_common.R")
suppressPackageStartupMessages({ library(lcmm); library(parallel) })
daily <- read_csv(paste0(OUT, "daily.csv.gz"), show_col_types = FALSE)

lm4 <- coh %>% filter(subject_id %in% cov$subject_id, t_exit > 4) %>%
  mutate(time = t_exit - 4, ev = factor(status, levels = c("censor30", "icu", "compete")))     # Follow-up from 96-h landmark
ld <- daily %>% filter(subject_id %in% lm4$subject_id, d <= 3, !is.na(si_median)) %>%
  transmute(subject_id, d, si10 = si_median * 10) %>% arrange(subject_id, d)
lm4 <- lm4 %>% filter(subject_id %in% ld$subject_id) %>% left_join(cov, by = "subject_id")
ld  <- ld %>% mutate(id = as.integer(factor(subject_id, levels = lm4$subject_id))) %>% as.data.frame()
lm4 <- lm4 %>% mutate(id = row_number())
cat("Landmark cohort:", nrow(lm4), "patients; post-landmark ICU admissions:", sum(lm4$status == "icu"), "; measurements:", nrow(ld), "\n")

# Posterior probability summary metrics (shared across full-cohort and CV splits)
pp_stats <- function(P, cls, K) {
  mx <- apply(P, 1, max)
  tibble(n = nrow(P), min_pct = 100 * min(tabulate(cls, K)) / nrow(P),
         min_appa = min(sapply(1:K, function(j) mean(P[cls == j, j])), na.rm = TRUE),
         maxpp_med = median(mx), maxpp_q1 = quantile(mx, .25), maxpp_q3 = quantile(mx, .75), maxpp_min = min(mx),
         pct_ge70 = 100 * mean(mx >= .7), pct_ge90 = 100 * mean(mx >= .9),
         rel_entropy = if (K == 1) 1 else 1 - sum(-P * log(pmax(P, 1e-300))) / (nrow(P) * log(K)))   # Relative entropy (1 = exact separation)
}

# ---------- 1 & 2. Full cohort: linear/quadratic x 1-6 classes, 30 vs 5 random starts ----------
RNGkind("L'Ecuyer-CMRG"); set.seed(2026)
t0 <- Sys.time()
m1_lin  <- hlme(si10 ~ d, subject = "id", ng = 1, data = ld, verbose = FALSE)
m1_quad <- hlme(si10 ~ d + I(d^2), subject = "id", ng = 1, data = ld, verbose = FALSE)
jobs <- expand.grid(ng = 2:6, form = c("linear", "quad"), starts = c(30, 5), stringsAsFactors = FALSE)
mods <- mclapply(seq_len(nrow(jobs)), function(i) {
  parallel:::setDefaultClusterOptions(port = 12000 + i)                  # Distinct PSOCK ports per worker to avoid port collisions
  k <- jobs$ng[i]; s <- jobs$starts[i]
  if (jobs$form[i] == "linear") {
    gridsearch(rep = s, maxiter = 30, minit = m1_lin, hlme(si10 ~ d, mixture = ~ d, subject = "id", ng = k, data = ld, nproc = 4, verbose = FALSE))
  } else {
    gridsearch(rep = s, maxiter = 30, minit = m1_quad, hlme(si10 ~ d + I(d^2), mixture = ~ d + I(d^2), subject = "id", ng = k, data = ld, nproc = 4, verbose = FALSE))
  }
}, mc.cores = 10, mc.set.seed = TRUE, mc.preschedule = FALSE)
labs <- bind_rows(tibble(ng = 1, form = c("linear", "quad"), starts = 30), tibble(ng = 1, form = c("linear", "quad"), starts = 5), jobs)
mods <- c(list(m1_lin, m1_quad, m1_lin, m1_quad), mods)                  # 1-class models do not require random starts
stopifnot(all(sapply(mods, function(m) m$ng) == labs$ng))
cat("Full-cohort LCGM fitting elapsed:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")

fit <- bind_rows(lapply(seq_along(mods), function(i) {
  m <- mods[[i]]; K <- m$ng; P <- as.matrix(m$pprob[, paste0("prob", 1:K), drop = FALSE])
  npm <- length(m$best); N <- m$ns
  bind_cols(labs[i, ], tibble(conv = m$conv, npm = npm, loglik = m$loglik,
                              AIC = -2 * m$loglik + 2 * npm, BIC = m$BIC,
                              SABIC = -2 * m$loglik + npm * log((N + 2) / 24)),          # Sample-size-adjusted BIC
            pp_stats(P, m$pprob$class, K),
            tibble(class_pct = paste(round(100 * tabulate(m$pprob$class, K) / N, 1), collapse = "/"),
                   appa = paste(round(sapply(1:K, function(j) mean(P[m$pprob$class == j, j])), 3), collapse = "/")))
})) %>% arrange(starts, form, ng)
write_csv(fit, paste0(RES, "A9_fit.csv"))
cat("\n===== Fit indices (30 random starts) =====\n")
print(fit %>% filter(starts == 30) %>% select(form, ng, conv, loglik, AIC, BIC, SABIC, min_pct, min_appa, maxpp_med, pct_ge70, pct_ge90, rel_entropy, class_pct) %>%
        mutate(across(where(is.double), ~ round(.x, 3))) %>% as.data.frame())
sel <- fit %>% filter(starts == 30, conv == 1, min_pct >= 5, min_appa > 0.7, ng >= 2) %>% group_by(form) %>% slice_min(BIC, n = 1) %>% ungroup()
cat("Selected model by time function:\n"); print(as.data.frame(sel %>% select(form, ng, BIC)))
if (!isTRUE(sel$ng[sel$form == "quad"] == 5)) warning("Selected quadratic model is not 5-class; verify clinical group mapping.")
cat("\n===== Starting-value sensitivity: 30 vs 5 random starts =====\n")
print(fit %>% select(form, ng, starts, loglik, BIC, class_pct) %>% pivot_wider(names_from = starts, values_from = c(loglik, BIC, class_pct)) %>%
        mutate(d_loglik = loglik_30 - loglik_5) %>% as.data.frame())

# ---------- Quadratic 5-class model: class ordering, shapes, and classification quality ----------
fm <- mods[[which(labs$form == "quad" & labs$ng == 5 & labs$starts == 30)]]
ord <- as_tibble(fm$pprob) %>% left_join(ld %>% group_by(id) %>% summarise(m = mean(si10)), by = "id") %>%
  group_by(class) %>% summarise(m = mean(m)) %>% arrange(m) %>% mutate(C = row_number())      # Order C1-C5 by ascending mean day 0-3 SI
Pf <- as.matrix(fm$pprob[, paste0("prob", 1:5)])[, ord$class]                                # Reorder posterior probability columns to C1-C5
cls <- tibble(id = fm$pprob$id, C = ord$C[match(fm$pprob$class, ord$class)])
traj_full <- predictY(fm, newdata = data.frame(d = 0:3), var.time = "d")$pred[, ord$class]   # 4 days x 5 classes (SI x 10)
if (!(traj_full[1, 3] > traj_full[4, 3] && traj_full[1, 5] < traj_full[3, 5])) stop("Unexpected class shape ordering for C3/C5.")
grp_map <- c("G1", "G1", "G3", "G2", "G4")                                                   # Map C1-C5 -> clinical groups G1-G4
cls <- cls %>% mutate(G = grp_map[C]) %>% bind_cols(as_tibble(Pf, .name_repair = ~ paste0("prob_C", 1:5)))
qual <- bind_rows(pp_stats(Pf, cls$C, 5) %>% mutate(level = "class C1-C5"),
                  pp_stats(cbind(Pf[, 1] + Pf[, 2], Pf[, 4], Pf[, 3], Pf[, 5]), as.integer(factor(cls$G)), 4) %>% mutate(level = "group G1-G4"))
write_csv(qual, paste0(RES, "A9_classification_quality.csv"))
prof <- tibble(C = 1:5, G = grp_map, n = tabulate(cls$C, 5), pct = 100 * n / nrow(cls),
               appa = sapply(1:5, function(j) mean(Pf[cls$C == j, j]))) %>%
  bind_cols(as_tibble(t(traj_full) / 10, .name_repair = ~ paste0("pred_d", 0:3))) %>%
  left_join(ld %>% left_join(cls %>% select(id, C), by = "id") %>% group_by(C, d) %>% summarise(med = median(si10) / 10, .groups = "drop") %>%
              pivot_wider(names_from = d, values_from = med, names_prefix = "obs_d"), by = "C")
write_csv(prof, paste0(RES, "A9_class_profile.csv"))
cat("\n===== Quadratic 5-class profiles (SI) and AvePP =====\n"); print(as.data.frame(prof %>% mutate(across(where(is.double), ~ round(.x, 3)))))
cat("Classification quality:\n"); print(as.data.frame(qual %>% mutate(across(where(is.double), ~ round(.x, 3)))))
saveRDS(mods[labs$starts == 30], paste0(RES, "A9_lcgm_models.rds"))
write_csv(lm4 %>% select(id, subject_id) %>% inner_join(cls, by = "id") %>% select(-id), paste0(OUT, "A9_class.csv.gz"))

# Fine-grid predicted trajectories and observed distributions for plotting
pr <- predictY(fm, newdata = data.frame(d = seq(0, 3, by = 0.1)), var.time = "d")$pred[, ord$class]
write_csv(as_tibble(pr / 10, .name_repair = ~ paste0("C", 1:5)) %>% mutate(d = seq(0, 3, by = 0.1)) %>%
            pivot_longer(-d, names_to = "C", values_to = "si") %>% mutate(G = grp_map[as.integer(sub("C", "", C))]), paste0(RES, "A9_traj_pred.csv"))
obs <- ld %>% left_join(cls %>% select(id, C, G), by = "id")
write_csv(bind_rows(obs %>% mutate(level = "class", grp = paste0("C", C)), obs %>% mutate(level = "group", grp = G)) %>%
            group_by(level, grp, d) %>% summarise(n = n(), med = median(si10) / 10, q1 = quantile(si10, .25) / 10, q3 = quantile(si10, .75) / 10, .groups = "drop"),
          paste0(RES, "A9_traj_obs.csv"))

# ---------- 3. Five repetitions of five-fold cross-validation (quadratic 5-class) ----------
ids <- unique(ld$id)
folds <- bind_rows(lapply(1:5, function(r) tibble(id = ids, r = r, f = sample(rep(1:5, length.out = length(ids))))))
pm <- as.matrix(expand.grid(rep(list(1:5), 5))); perms <- pm[apply(pm, 1, function(x) length(unique(x)) == 5), ]   # All 5! = 120 class permutations
jobs_cv <- expand.grid(f = 1:5, r = 1:5)
t0 <- Sys.time()
cv <- mclapply(seq_len(nrow(jobs_cv)), function(i) {
  parallel:::setDefaultClusterOptions(port = 12100 + i)
  r <- jobs_cv$r[i]; f <- jobs_cv$f[i]
  dtr <- ld[ld$id %in% folds$id[folds$r == r & folds$f != f], ]; dte <- ld[ld$id %in% folds$id[folds$r == r & folds$f == f], ]
  m1f <- hlme(si10 ~ d + I(d^2), subject = "id", ng = 1, data = dtr, verbose = FALSE)
  mf <- gridsearch(rep = 10, maxiter = 30, minit = m1f, hlme(si10 ~ d + I(d^2), mixture = ~ d + I(d^2), subject = "id", ng = 5, data = dtr, nproc = 4, verbose = FALSE))
  pt <- predictY(mf, newdata = data.frame(d = 0:3), var.time = "d")$pred
  D <- t(sapply(1:5, function(a) sapply(1:5, function(b) sqrt(sum((pt[, a] - traj_full[, b])^2)))))  # Euclidean distance matrix across days 0-3
  best <- perms[which.min(apply(perms, 1, function(p) sum(D[cbind(1:5, p)]))), ]                      # Optimal permutation matching split to full cohort
  ctr <- best[mf$pprob$class]
  pc <- predictClass(mf, newdata = dte, subject = "id")                                               # Classify held-out sample
  Pte <- as.matrix(pc[, paste0("prob", 1:5)]); Pte[, best] <- Pte; cte <- best[pc$class]
  ref <- cls$C[match(pc$id, cls$id)]                                                                  # Full-cohort reference class
  po <- mean(cte == ref); pe <- sum(tabulate(cte, 5) * tabulate(ref, 5)) / length(ref)^2
  list(fold = bind_cols(tibble(r = r, f = f, conv = mf$conv, n_train = mf$ns), pp_stats(Pte, cte, 5),
                        tibble(agree = 100 * po, kappa = (po - pe) / (1 - pe))),
       class = tibble(r = r, f = f, C = 1:5, train_pct = 100 * tabulate(ctr, 5) / length(ctr),
                      test_pct = 100 * tabulate(cte, 5) / length(cte),
                      test_appa = sapply(1:5, function(j) mean(Pte[cte == j, j])),
                      agree_c = 100 * sapply(1:5, function(j) mean(cte[ref == j] == j)),
                      rmse = sapply(1:5, function(b) sqrt(mean((pt[, which(best == b)] - traj_full[, b])^2)) / 10),
                      d0 = pt[1, match(1:5, best)] / 10, d1 = pt[2, match(1:5, best)] / 10,
                      d2 = pt[3, match(1:5, best)] / 10, d3 = pt[4, match(1:5, best)] / 10),
       assign = tibble(id = pc$id, r = r, C_cv = cte))
}, mc.cores = 13, mc.set.seed = TRUE, mc.preschedule = FALSE)
err <- sapply(cv, inherits, "try-error"); if (any(err)) { print(cv[err][[1]]); stop("Cross-validation failed on splits: ", paste(which(err), collapse = ", ")) }
cat("\nCross-validation elapsed:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")

cvf <- bind_rows(lapply(cv, `[[`, "fold")); cvc <- bind_rows(lapply(cv, `[[`, "class")); cva <- bind_rows(lapply(cv, `[[`, "assign"))
cva <- cva %>% left_join(cls %>% select(id, C, G), by = "id") %>% mutate(G_cv = grp_map[C_cv])
cvs <- bind_rows(cva %>% group_by(level = C, id) %>% summarise(n_same = max(tabulate(C_cv, 5)), n_eq = sum(C_cv == C), modal_eq = which.max(tabulate(C_cv, 5)) == first(C), .groups = "drop") %>%
                   mutate(level = paste0("C", level)),
                 cva %>% group_by(level = G, id) %>% summarise(n_same = max(table(G_cv)), n_eq = sum(G_cv == G), modal_eq = names(which.max(table(G_cv))) == first(G), .groups = "drop")) %>%
  group_by(level) %>% summarise(n = n(), pct_5of5_same = 100 * mean(n_same == 5), pct_5of5_eq_full = 100 * mean(n_eq == 5),
                                pct_ge4_eq_full = 100 * mean(n_eq >= 4), pct_modal_eq_full = 100 * mean(modal_eq), .groups = "drop")
po_g <- mean(cva$G_cv == cva$G); pe_g <- sum(table(factor(cva$G_cv, paste0("G", 1:4))) * table(factor(cva$G, paste0("G", 1:4)))) / nrow(cva)^2
cvs <- bind_rows(cvs, tibble(level = "all_class", n = n_distinct(cva$id), pct_5of5_same = 100 * mean(cva %>% group_by(id) %>% summarise(s = max(tabulate(C_cv, 5))) %>% pull(s) == 5)),
                 tibble(level = "pooled_group", n = nrow(cva), pct_5of5_same = NA, agree = 100 * po_g, kappa = (po_g - pe_g) / (1 - pe_g)))
write_csv(cvf, paste0(RES, "A9_cv_fold.csv")); write_csv(cvc, paste0(RES, "A9_cv_class.csv")); write_csv(cvs, paste0(RES, "A9_cv_subject.csv"))
cat("\n===== Cross-validation summary across 25 splits (median [min, max]) =====\n")
print(cvf %>% summarise(across(c(conv, min_pct, min_appa, maxpp_med, pct_ge70, pct_ge90, rel_entropy, agree, kappa),
                               ~ sprintf("%.3f [%.3f, %.3f]", median(.x), min(.x), max(.x)))) %>% pivot_longer(everything()) %>% as.data.frame())
cat("By class:\n")
print(cvc %>% group_by(C) %>% summarise(across(c(train_pct, test_pct, test_appa, agree_c, rmse, d0, d1, d2, d3),
                                               ~ sprintf("%.3f [%.3f, %.3f]", median(.x, na.rm = TRUE), min(.x, na.rm = TRUE), max(.x, na.rm = TRUE)))) %>% as.data.frame())
cat("Subject-level reassignment consistency across 5 repetitions:\n"); print(as.data.frame(cvs %>% mutate(across(where(is.double), ~ round(.x, 3)))))

# ---------- Primary outcome Cox models across 4 trajectory groups ----------
lm4 <- lm4 %>% left_join(cls %>% select(id, G), by = "id") %>% mutate(G = factor(G))
cat("\nTrajectory group sizes and post-landmark ICU admissions:\n"); print(lm4 %>% group_by(G) %>% summarise(n = n(), pct = round(100 * n() / nrow(lm4), 1), icu = sum(status == "icu")) %>% as.data.frame())
ppl <- cls %>% transmute(id, G1 = prob_C1 + prob_C2, G2 = prob_C4, G3 = prob_C3, G4 = prob_C5) %>%
  pivot_longer(-id, names_to = "G", values_to = "w")                                          # Posterior-probability weighting across 4 groups
hr <- bind_rows(lapply(c("G1", "G3"), function(rf) {
  d1 <- lm4 %>% mutate(G = relevel(G, ref = rf))
  dw <- d1 %>% select(-G) %>% inner_join(ppl, by = "id") %>% mutate(G = relevel(factor(G), ref = rf))
  cx <- list(unadjusted = coxph(Surv(time, status == "icu") ~ G, data = d1),
             reduced    = coxph(as.formula(paste("Surv(time, status == 'icu') ~ G +", covr_f)), data = d1),
             full       = coxph(as.formula(paste("Surv(time, status == 'icu') ~ G +", cov_f)), data = d1),
             ppweighted_full = coxph(as.formula(paste("Surv(time, status == 'icu') ~ G +", cov_f)), data = dw, weights = w, cluster = id))
  bind_rows(lapply(names(cx), function(m) {
    s <- summary(cx[[m]]); r <- grep("^G", rownames(s$conf.int))
    tibble(ref = rf, model = m, term = paste(sub("^G", "", rownames(s$conf.int)[r]), "vs", rf),
           HR = s$conf.int[r, 1], lo = s$conf.int[r, 3], hi = s$conf.int[r, 4], p = s$coefficients[r, ncol(s$coefficients)])
  }))
})) %>% filter(ref == "G1" | term == "G4 vs G3")
write_csv(hr, paste0(RES, "A9_group_hr.csv"))
cat("\n===== Trajectory group HRs =====\n")
print(hr %>% mutate(est = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi), p = signif(p, 2)) %>% select(model, term, est, p) %>%
        pivot_wider(names_from = model, values_from = c(est, p)) %>% as.data.frame())

# ---------- Aalen-Johansen cumulative incidence (competing events: discharge / ward death) ----------
aj <- survfit(Surv(time, ev) ~ G, data = lm4)
j <- which(aj$states == "icu")
cif <- tibble(G = sub("G=", "", rep(names(aj$strata), aj$strata)), time = aj$time,
              cif = aj$pstate[, j], lo = aj$lower[, j], hi = aj$upper[, j])
write_csv(cif, paste0(RES, "A9_group_cif.csv"))
cat("Day-30 cumulative incidence (26 days post-landmark, %):\n")
print(cif %>% group_by(G) %>% slice_tail(n = 1) %>% mutate(across(c(cif, lo, hi), ~ round(100 * .x, 2))) %>% as.data.frame())
