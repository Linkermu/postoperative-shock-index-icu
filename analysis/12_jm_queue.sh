#!/bin/bash
# Batch runner for primary Bayesian joint longitudinal-survival models (runs 1 model at a time, 3 MCMC chains = 3 cores)
# Skips any model whose output CSV already exists, allowing safe resumption after interruption
# Usage: bash analysis/12_jm_queue.sh > logs/A12_queue.log 2>&1
cd "$(dirname "$0")/.."
mkdir -p logs results
for job in "icu m3 value" "icu m1 value" "icu m2 value" \
           "reop m1 value" "reop m2 value" "reop m3 value" "aki m1 value" "aki m2 value" "aki m3 value" \
           "icu m3 slope" "icu m1 slope" "icu m2 slope" \
           "reop m1 slope" "reop m2 slope" "reop m3 slope" "aki m1 slope" "aki m2 slope" "aki m3 slope"; do
  tag=${job// /_}
  if [ -f results/A12_jm_${tag}.csv ]; then echo "$(date '+%F %T') Skipping ${tag} (already exists)"; continue; fi
  echo "$(date '+%F %T') Starting ${tag}"
  R_PROFILE=/dev/null OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript analysis/12_jm.R $job > logs/A12_${tag}.log 2>&1
  echo "$(date '+%F %T') Finished ${tag}, exit code $?"
done
echo "$(date '+%F %T') All primary joint models completed"
