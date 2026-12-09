#!/bin/bash
# Batch runner for complete-case Bayesian joint models (9 models, 1 at a time, 3 MCMC chains = 3 cores)
# Skips any model whose output CSV already exists, allowing safe resumption after interruption
# Usage: bash analysis/42_sens_cc_jm_queue.sh > logs/A25b_queue.log 2>&1
cd "$(dirname "$0")/.."
mkdir -p logs results
for job in "icu m3" "icu m1" "icu m2" "reop m1" "reop m2" "reop m3" "aki m1" "aki m2" "aki m3"; do
  tag=${job// /_}
  if [ -f results/A25b_jm_cc_${tag}.csv ]; then echo "$(date '+%F %T') Skipping ${tag} (already exists)"; continue; fi
  echo "$(date '+%F %T') Starting ${tag}"
  R_PROFILE=/dev/null OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript analysis/42_sens_cc_jm.R $job > logs/A25b_${tag}.log 2>&1
  echo "$(date '+%F %T') Finished ${tag}, exit code $?"
done
echo "$(date '+%F %T') All complete-case joint models completed"
