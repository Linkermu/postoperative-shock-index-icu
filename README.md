# Longitudinal Postoperative Shock Index and Unplanned Intensive Care Unit Admission After Abdominal Surgery

Core statistical analysis scripts for the retrospective cohort study:

> **Longitudinal Postoperative Shock Index and Unplanned Intensive Care Unit Admission After Abdominal Surgery: A Retrospective Cohort Study**
> He Hong<sup>1,&dagger;</sup>, Yuqing Feng<sup>2,&dagger;</sup>, Guangyao Li<sup>3</sup>, Wenling Song<sup>4,*</sup>, Kun Li<sup>5,6,*</sup>

## Repository Scope

This repository provides the **core statistical modeling, trajectory, risk-stratification, and sensitivity analysis scripts** used to generate the analytical results reported in the manuscript. Raw database extraction, vital sign pairing, and cohort preprocessing scripts are not included; all preprocessing definitions and eligibility criteria are detailed in the manuscript Methods and Supplementary Methods.

## Data Availability

This repository contains **no patient-level data**. Both datasets analyzed in this study are publicly accessible de-identified perioperative repositories:

- **INSPIRE (v1.4.2, Seoul National University Hospital, 2011–2020):** Available via PhysioNet ([https://physionet.org/content/inspire/](https://physionet.org/content/inspire/)) upon completion of credentialed access requirements.
- **MOVER (University of California, Irvine):** Available via the UCI MOVER portal ([https://mover.ics.uci.edu/](https://mover.ics.uci.edu/)) after signing the data use agreement.

Before running the scripts, place the derived analysis-ready datasets under `data/derived/` (`cohort.csv.gz`, `cov.csv.gz`, `panel.csv.gz`, and corresponding secondary/landmark input tables constructed per the manuscript Methods and Supplementary Methods).

## Repository Structure

```text
.
├── 00_common.R                       # Shared covariate definitions (Models 1–3) and analytical panel loader
└── analysis/
    ├── 11_tdcox.R                    # Time-dependent cause-specific Cox models (Models 1–3; Table 2)
    ├── 12_jm.R                       # Bayesian joint longitudinal–survival models via JMbayes2 (Table 2)
    ├── 12_jm_queue.sh                # Batch runner for all primary joint models
    ├── 13_dynpred_icu.R              # Dynamic 7-day individual ICU risk predictions at 48, 72, 96 h (Fig. S3a)
    ├── 14_dynpred_reop.R             # Dynamic 7-day individual reoperation risk predictions (Fig. S3b)
    ├── 15_ph_rcs.R                   # Scaled Schoenfeld residuals (Fig. S1) & restricted cubic splines (Fig. S2)
    ├── 20_traj_lcgm.R                # 96-h landmark LCGM fitting (1–6 classes) & 5x5 CV reproducibility (Tables S4–S5, Fig. S4)
    ├── 21_traj_outcomes.R            # Trajectory group Cox models, posterior-probability weighting & Aalen–Johansen CIFs (Table 3, Fig. S5)
    ├── 30_subgroup.R                 # 10 prespecified subgroup interaction analyses in Model 3 (Fig. 2)
    ├── 31_risk_strata.R              # PATH baseline risk stratification: 10-fold ridge, quartile HRs & 7-day ARD (Fig. 3, Fig. S6)
    ├── 40_sens_exposure_forms.R      # Sensitivity analysis 1: alternative previous-day SI definitions (Table S7)
    ├── 41_sens_cc_cox.R              # Sensitivity analysis 2a: complete-case time-dependent Cox models (Table S9)
    ├── 42_sens_cc_jm.R               # Sensitivity analysis 2b: complete-case Bayesian joint models (Table S9)
    ├── 42_sens_cc_jm_queue.sh        # Batch runner for complete-case joint models
    ├── 43_sens_cc_traj.R             # Sensitivity analysis 2c: complete-case landmark trajectory models (Table S10)
    └── 44_sens_ps_ato.R              # Sensitivity analysis 3: day 0 SI >= 0.70 overlap-weighted PS Cox models (Table S11, Fig. S7)
```

## Software Environment

All statistical analyses were performed in **R (version 4.5.3)** using the following main packages:

- `tidyverse`, `splines`
- `survival` (time-dependent cause-specific Cox models, Schoenfeld residuals, Aalen–Johansen cumulative incidence)
- `rms` (restricted cubic splines)
- `JMbayes2`, `nlme` (Bayesian joint longitudinal–survival models and dynamic individual predictions)
- `lcmm` (latent class growth models)
- `mice` (multiple imputation by chained equations)
- `glmnet` (cross-fitted ridge regression for PATH baseline risk modeling)
- `WeightIt` (overlap-weighted propensity score analysis)

## Running the Core Analyses

Run all scripts from the repository root directory so `source("00_common.R")` resolves cleanly:

```bash
# Primary time-dependent Cox models and diagnostics
Rscript analysis/11_tdcox.R
Rscript analysis/15_ph_rcs.R

# Bayesian joint longitudinal–survival models and dynamic predictions
bash analysis/12_jm_queue.sh
Rscript analysis/13_dynpred_icu.R
Rscript analysis/14_dynpred_reop.R

# 96-h landmark early SI trajectories and internal reproducibility
Rscript analysis/20_traj_lcgm.R
Rscript analysis/21_traj_outcomes.R

# Subgroup and PATH baseline risk stratification analyses
Rscript analysis/30_subgroup.R
Rscript analysis/31_risk_strata.R

# Sensitivity analyses
Rscript analysis/40_sens_exposure_forms.R
Rscript analysis/41_sens_cc_cox.R
bash analysis/42_sens_cc_jm_queue.sh
Rscript analysis/43_sens_cc_traj.R
Rscript analysis/44_sens_ps_ato.R
```

## License

This code is released under the [MIT License](LICENSE).
