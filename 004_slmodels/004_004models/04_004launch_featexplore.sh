#!/usr/bin/env bash

### ... 0. RESOLVE PATHS -----------------------------------------------------------------------------------------------
PROJECT_DIR=${PROJECT_DIR:-$(pwd)}

### ... 1. MODELS LIST -------------------------------------------------------------------------------------------------
valid_models=( # M0_dSL
  M0_base M0_dSL_A M0_base_A
  M1_DE M1_P M1_A M1_C # M1_M
  # M2_DE_P M2_DE_A M2_DE_M M2_DE_C
  # M2_P_A M2_P_M M2_P_C
  # M2_A_M M2_A_C
  # M2_M_C
  # M3_DE_P_A M3_DE_P_M M3_DE_P_C
  # M3_DE_A_M M3_DE_A_C M3_DE_M_C
  # M3_P_A_M M3_P_A_C M3_P_M_C
  # M3_A_M_C
  M4_noM
  # M5_ALL
  M6_MUTEX_1vs1 M6_MUTEX_4vs4 M6_MUTEX_4vs1
  M6_MUTEX_sUU M6_MUTEX_sOO M6_MUTEX_sUO M6_MUTEX_sOU
  M7_ALL_M_1vs1 M7_ALL_M_4vs4
  M7_ALL_M_sUU M7_ALL_M_sOO
  M7_ALL_M_4vs1 M7_ALL_M_sUO M7_ALL_M_sOU
  M4_noDE M4_noP M4_noA M4_noC
  )
  
  
models=("${valid_models[@]}")

### ... 2. ARGUMENTS ---------------------------------------------------------------------------------------------------
learners=("EN" "XGB")                     ## ("RF")
dsms=("DSM1" "DSM2" "DSM3")         ## ("DSM1" "DSM2" "DSM3")
weights=("notW")    ## ("notW" "W2" "W5" "W10")

# MAX_JOBS=8 ## 15. ABS_MAX: 20x3x4= 240
MAX_TASKS=30
submitted_jobs=0

### ... 3. RUN MODELS --------------------------------------------------------------------------------------------------
total_expected=$(( ${#models[@]} * ${#learners[@]} * ${#dsms[@]} * ${#weights[@]} ))
echo "Total jobs to submit: $total_expected"

for model in "${models[@]}"; do
  for learner in "${learners[@]}"; do
    for dsm in "${dsms[@]}"; do
      for weight in "${weights[@]}"; do

        while true; do
        
          queue_all=$(squeue -u "$USER" -h -o "%j")
          queue_running=$(squeue -u "$USER" -h -t R -o "%j")
          queue_pending=$(squeue -u "$USER" -h -t PD -o "%j")
        
          running_tasks=$(printf "%s\n" "$queue_running" | grep "^featex_" | wc -l)
          pending_tasks=$(printf "%s\n" "$queue_pending" | grep "^featex_" | wc -l)
          total_tasks=$(printf "%s\n" "$queue_all" | grep "^featex_" | wc -l)
          
          remaining_jobs=$((total_expected - submitted_jobs))
          still_running=$((running_tasks + pending_tasks))
          
          if [ "$total_expected" -gt 0 ]; then
            progress=$(awk "BEGIN {printf \"%.1f\", ($submitted_jobs/$total_expected)*100}")
          else
            progress=0
          fi

          
          cpu_used=$(( running_tasks * 6 ))

          free_slots=$((MAX_TASKS - running_tasks))
          [ "$free_slots" -lt 0 ] && free_slots=0
          
          all_running=$(echo "$queue_running" | wc -l)
          all_pending=$(echo "$queue_pending" | wc -l)
          
          if [ "$running_tasks" -lt "$MAX_TASKS" ] && [ "$pending_tasks" -eq 0 ]; then
            break
          fi
          
          if [ "$running_tasks" -ge "$MAX_TASKS" ]; then
            reason="running limit reached ($running_tasks/$MAX_TASKS)"
          
          elif [ "$pending_tasks" -gt 0 ]; then
            reason="waiting for $pending_tasks pending tasks to start"
            
          else
            break
          fi

        
          echo "--------------------------------------------------"
          echo "QUEUE STATUS FEATEX"
          echo "Progress : $submitted_jobs / $total_expected ($progress%)"
          echo "Not yet submitted : $remaining_jobs"
          echo "Still in queue    : $still_running"
          echo ""
          echo "Running : $running_tasks / $MAX_TASKS"
          echo "Pending : $pending_tasks"
          echo "Total   : $total_tasks"
          echo "Free    : $free_slots slots"
          echo "CPUs in use   : $cpu_used /180"
          echo ""
          echo ""
          echo "RUNNING:"
          squeue -u "$USER" -h -t R -o "%j" | grep "^featex_" | sort | uniq
          echo "ALL JOBS. Running: $all_running | Pending: $all_pending"
          echo "Action : $reason"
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
        echo "Submitting [$submitted_jobs/$total_expected | $progress%]: $model $learner $dsm $weight"

        sbatch \
          --job-name="featex_${model}_${learner}_${dsm}_${weight}" \
          --export=model=$model,learner=$learner,dsm=$dsm,W=$weight \
          "$PROJECT_DIR/004_004models/slurm/s04_004featexplore.slurm"
        
        sleep 2
        
      done
    done
  done
done
