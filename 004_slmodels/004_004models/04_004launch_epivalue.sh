#!/usr/bin/env bash

### ... 0. RESOLVE PATHS -----------------------------------------------------------------------------------------------
PROJECT_DIR=${PROJECT_DIR:-$(pwd)}

### ... 1. MODELS LIST -------------------------------------------------------------------------------------------------
valid_models=(
  GEN_basic_cp_DEAmet  GEN_basic_cp_MUTEXmet 
  GEN_basic_cp_CRGS GEN_basic_cp_ATAC
  GEN_basic_kr_DEAmet GEN_basic_kr_MUTEXmet GEN_basic_kr_CRGS GEN_basic_kr_ATAC
  GEN_coexpr_cp_DEAmet GEN_coexpr_cp_MUTEXmet GEN_coexpr_cp_CRGS GEN_coexpr_cp_ATAC
  GEN_coexpr_kr_DEAmet GEN_coexpr_kr_MUTEXmet GEN_coexpr_kr_CRGS GEN_coexpr_kr_ATAC
  GEN_expr_cp_DEAmet GEN_expr_cp_MUTEXmet GEN_expr_cp_CRGS GEN_expr_cp_ATAC
  GEN_expr_kr_DEAmet GEN_expr_kr_MUTEXmet GEN_expr_kr_CRGS GEN_expr_kr_ATAC
  GEN_cp_expr_coexpr_DEAmet GEN_cp_expr_coexpr_MUTEXmet GEN_cp_expr_coexpr_CRGS GEN_cp_expr_coexpr_ATAC
  GEN_kr_expr_coexpr_DEAmet GEN_kr_expr_coexpr_MUTEXmet GEN_kr_expr_coexpr_CRGS GEN_kr_expr_coexpr_ATAC
  GEN_met_cp GEN_met_kr
  GEN_metexpr_cp GEN_metexpr_kr
  GEN_met_cp_CRGS GEN_met_kr_CRGS
  GEN_metexpr_cp_CRGS GEN_metexpr_kr_CRGS
  GEN_met_cp_ATAC GEN_met_kr_ATAC
  GEN_metexpr_cp_ATAC GEN_metexpr_kr_ATAC
  GEN_cp_CRGS_ATAC GEN_kr_CRGS_ATAC
  GEN_EPI_basic_cp GEN_EPI_basic_kr
  GEN_EPI_core_cp GEN_EPI_core_kr
  GEN_EPI_global_cp GEN_EPI_global_kr
  GEN_nomet_DEAmet GEN_nomet_MUTEXmet GEN_nomet_CRGS GEN_nomet_ATAC 
  GEN_coexpr_DEAmet GEN_coexpr_MUTEXmet GEN_coexpr_CRGS GEN_coexpr_ATAC 
  GEN_expr_DEAmet GEN_expr_MUTEXmet GEN_expr_CRGS GEN_expr_ATAC
  GEN_expr_coexpr_DEAmet GEN_expr_coexpr_MUTEXmet GEN_expr_coexpr_CRGS GEN_expr_coexpr_ATAC 
  GEN_met
  GEN_met_CRGS
  GEN_met_ATAC 
  GEN_CRGS_ATAC GEN_EPI_basic 
  GEN_metexpr GEN_metexpr_CRGS GEN_metexpr_ATAC GEN_expr_CRGS_ATAC GEN_EPI_basicexpr GEN_EPI_global 
  )
  
models=("${valid_models[@]}")

### ... 2. ARGUMENTS ---------------------------------------------------------------------------------------------------
learners=("EN")  # learners=("RF" "XGB" "EN")
dsms=("DSM3") # dsms=("DSM1" "DSM2" "DSM3")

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
        
        running_tasks=$(printf "%s\n" "$queue_running" | grep "^epivalue_" | wc -l)
        pending_tasks=$(printf "%s\n" "$queue_pending" | grep "^epivalue_" | wc -l)
        total_tasks=$(printf "%s\n" "$queue_all" | grep "^epivalue_" | wc -l)
          
        # total_jobs=$(printf "%s\n" "$queue_all" | grep "^epivalue_" | wc -l)
        # running_jobs=$(printf "%s\n" "$queue_running" | grep "^epivalue_" | wc -l)
        # pending_jobs=$(printf "%s\n" "$queue_pending" | grep "^epivalue_" | wc -l)
        # running_tasks=$(squeue -u "$USER" -h -t R -o "%j" | grep "^epivalue_" | wc -l)
        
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
        
        # echo "Current running epivalue tasks: $running_tasks"
        # if [ "$running_tasks" -lt "$MAX_TASKS" ]; then
        #   echo "[TEST] WOULD SUBMIT: $model $learner $dsm"
        #   break
        # else
        #   echo "[TEST] WOULD WAIT: $running_tasks running tasks (limit=$MAX_TASKS)"
        # fi
      
        echo "--------------------------------------------------"
        echo "QUEUE STATUS EPIVALUE JOBS"
        echo "Running : $running_tasks / $MAX_TASKS"
        echo "Pending : $pending_tasks"
        echo "Total   : $total_tasks"
        echo "Free    : $free_slots slots"
        echo "CPUs in use   : $cpu_used /200"
        echo ""
        echo "RUNNING:"
        squeue -u "$USER" -h -t R -o "%j" | grep "^epivalue_" | sort | uniq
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
        --job-name="epivalue_${model}_${learner}_${dsm}" \
        --export=model=$model,learner=$learner,dsm=$dsm \
        "$PROJECT_DIR/004_004models/slurm/s04_004epivalue.slurm"

    done
  done
done


