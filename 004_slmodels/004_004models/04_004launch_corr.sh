#!/usr/bin/env bash

### ... 0. RESOLVE PATHS -----------------------------------------------------------------------------------------------
PROJECT_DIR=${PROJECT_DIR:-$(pwd)}

### ... 1. ARGUMENTS ---------------------------------------------------------------------------------------------------
learners=("RF" "XGB" "EN")  # learners=("RF" "XGB" "EN")
dsms=("DSM1" "DSM2" "DSM3") # dsms=("DSM1" "DSM2" "DSM3")

MAX_JOBS=9 ## ABS_MAX: 3x3= 9
submitted_jobs=0

### ... 2. RUN MODELS --------------------------------------------------------------------------------------------------
total_expected=$(( ${#learners[@]} * ${#dsms[@]} ))
echo "Total jobs to submit: $total_expected"

for learner in "${learners[@]}"; do
  for dsm in "${dsms[@]}"; do
    
    while true; do
    
      # queue_all=$(squeue -u $USER -h)
      # queue_running=$(squeue -u $USER -h -t R)
      # queue_pending=$(squeue -u $USER -h -t PD)
      queue_all=$(squeue -u $USER -h -o "%j")
      queue_running=$(squeue -u $USER -h -t R -o "%j")
      queue_pending=$(squeue -u $USER -h -t PD -o "%j")
    
      total_jobs=$(printf "%s\n" "$queue_all" | grep '^corr_' | wc -l)
      running_jobs=$(printf "%s\n" "$queue_running" | grep '^corr_' | wc -l)
      pending_jobs=$(printf "%s\n" "$queue_pending" | grep '^corr_' | wc -l)
    
      free_slots=$((MAX_JOBS - total_jobs))
      [ "$free_slots" -lt 0 ] && free_slots=0
    
      all_running=$(echo "$queue_running" | wc -l)
      all_pending=$(echo "$queue_pending" | wc -l)
    
      if [ "$total_jobs" -lt "$MAX_JOBS" ]; then
        break
      fi
    
      echo "--------------------------------------------------"
      echo "QUEUE STATUS CORR JOBS"
      echo "Running : $running_jobs"
      echo "Pending : $pending_jobs"
      echo "Total   : $total_jobs / $MAX_JOBS"
      echo "Free    : $free_slots slots"
      echo ""
      echo "ALL JOBS. Running: $all_running | Pending: $all_pending"
      echo "Action  : waiting for free slots..."
      echo "--------------------------------------------------"
    
      sleep 30
    
    done
  
    ((submitted_jobs++))
  
    if [ "$total_expected" -gt 0 ]; then
      progress=$(awk "BEGIN {printf \"%.1f\", ($submitted_jobs/$total_expected)*100}")
    else
      progress=0
    fi
  
    echo ""
    echo "Submitting [$submitted_jobs/$total_expected | $progress%]: $learner $dsm"

    sbatch \
      --job-name="corr_${learner}_${dsm}" \
      --export=learner=$learner,dsm=$dsm \
      "$PROJECT_DIR//004_004models/slurm/s04_004corr.slurm"

  done
done
