#!/usr/bin/env bash

### ... 0. RESOLVE PATHS -----------------------------------------------------------------------------------------------
PROJECT_DIR=${PROJECT_DIR:-$(pwd)}

### ... 1. MODELS LIST -------------------------------------------------------------------------------------------------
valid_models=(
  GEN_basic_cp GEN_basic_kr EPI_basic
  GEN_coexpr_cp GEN_coexpr_kr EPI_coexpr
  GEN_expr_cp GEN_expr_kr EPI_expr
  GEN_expr_cp_coexpr GEN_expr_kr_coexpr EPI_expr_coexpr
  EPI_full
  GEN_nomet
  GEN_no_metexpr EPI_met EPI_metexpr
  GEN_mutex_no_metexpr EPI_mutex_metexpr
  GEN_path_large
  HYB_path_small
  HYB_path_large
  GEN_basic_small
  GEN_basic_large
  GEN_coexpr_large
  HYB_coexpr_small
  HYB_coexpr_large
  GEN_expr_small
  GEN_expr_large
  GEN_coexpr
  GEN_expr_coexpr
  
  EPI_crgs # EPI_crgs: only RF 
  GEN_path_small
  GEN_coexpr_small
  HYB_basic_small
  HYB_expr_small

  HYB_basic_large
  HYB_expr_large
  GEN_expr_small_coexpr GEN_expr_large_coexpr HYB_expr_small_coexpr HYB_expr_large_coexpr
  )

  
models=("${valid_models[@]}")

### ... 2. ARGUMENTS ---------------------------------------------------------------------------------------------------
learners=("RF" "XGB" "EN")  # learners=("RF" "XGB" "EN")
dsms=("DSM1" "DSM2" "DSM3") # dsms=("DSM1" "DSM2" "DSM3")

MAX_TASKS=30 ## 30 concurrent tasks (~180 CPUs)
submitted_jobs=0

### ... 3. RUN MODELS --------------------------------------------------------------------------------------------------
total_expected=$(( ${#models[@]} * ${#learners[@]} * ${#dsms[@]} ))
echo "Total jobs to submit: $total_expected"

for model in "${models[@]}"; do
  for learner in "${learners[@]}"; do
    for dsm in "${dsms[@]}"; do

      while true; do
        
        queue_all=$(squeue -u "$USER" -h -o "%j")
        queue_running=$(squeue -u "$USER" -h -t R -o "%j")
        queue_pending=$(squeue -u "$USER" -h -t PD -o "%j")
        
        running_tasks=$(printf "%s\n" "$queue_running" | grep "^epigen_" | wc -l)
        pending_tasks=$(printf "%s\n" "$queue_pending" | grep "^epigen_" | wc -l)
        total_tasks=$(printf "%s\n" "$queue_all" | grep "^epigen_" | wc -l)
        
        cpu_used=$(( running_tasks * 6 ))

        free_slots=$((MAX_TASKS - running_tasks))
        [ "$free_slots" -lt 0 ] && free_slots=0
          
        all_running=$(squeue -u "$USER" -h -t R | wc -l)
        all_pending=$(squeue -u "$USER" -h -t PD | wc -l)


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
        echo "QUEUE STATUS EPIGENOMIC JOBS"
        echo "Running : $running_tasks / $MAX_TASKS"
        echo "Pending : $pending_tasks"
        echo "Total   : $total_tasks"
        echo "Free    : $free_slots slots"
        echo "CPUs in use   : $cpu_used /200"
        echo ""
        echo "RUNNING:"
        squeue -u "$USER" -h -t R -o "%j" | grep "^epigen_" | sort | uniq
        echo ""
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
      echo "Submitting [$submitted_jobs/$total_expected | $progress%]: $model $learner $dsm"

      sbatch \
        --job-name="epigen_${model}_${learner}_${dsm}" \
        --export=model=$model,learner=$learner,dsm=$dsm \
        "$PROJECT_DIR/004_004models/slurm/s04_004epigenomic.slurm"

    done
  done
done

