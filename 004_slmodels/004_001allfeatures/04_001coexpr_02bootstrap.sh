#!/usr/bin/env bash

ARACNE_JAR=${ARACNE_JAR:-aracne.jar}


### ========================= ARACNe COEXPR bootstrap ===========================
### Output: bootstrap networks for later consolidation: 04_001coexpr_03network.sh

cancerTypes=$CANCER_TYPE

for cancer in ${cancerTypes[@]}
  do
    echo "Running COEXPR-ARACNE BOOTSTRAPS for "$cancer""
    echo "error_file: running COEXPR-ARACNE BOOTSTRAPS for "$cancer"" >&2 # Directs to standard error
    
    mkdir -p /coexpr_outFolder_${cancer}
    
    java -Xmx5G -jar "$ARACNE_JAR" \
    -e /004_slmodels/${cancer}/01_features_results/COEXPR/aracne_inputs/expr_crgs_${cancer}.txt \
    -d /004_slmodels/${cancer}/01_features_results/COEXPR/aracne_inputs/expr_${cancer}.txt \
    -o /coexpr_outFolder_${cancer} \
    --tfs /004_slmodels/${cancer}/01_features_results/COEXPR/aracne_inputs/crgs_${cancer}.txt \
    --pvalue 1E-8 --seed 1 --calculateThreshold --nodpi

    for i in {1..1000}
      do
        printf "== Bootstraps calculation $i == \n"

        java -Xmx5G -jar "$ARACNE_JAR" \
        -e /004_slmodels/${cancer}/01_features_results/COEXPR/aracne_inputs/expr_crgs_${cancer}.txt \
        -d /004_slmodels/${cancer}/01_features_results/COEXPR/aracne_inputs/expr_${cancer}.txt \
        -o /coexpr_outFolder_${cancer} \
        --tfs /004_slmodels/${cancer}/01_features_results/COEXPR/aracne_inputs/crgs_${cancer}.txt \
        --pvalue 1E-8 --nodpi --seed $i --threads $SLURM_CPUS_PER_TASK

      done

    printf "\n end bootstraps \n"
    printf " ----------- TO CONSOLIDATE: RUN NEXT SCRIPT ---------------- \n "
    printf " ---------------- 04_001coexpr_03network.sh ----------------- \n "
    
    echo "Finished COEXPR-ARACNE bootstrap for $cancer"
    echo "error_file: finished COEXPR-ARACNE bootstrap for $cancer" >&2 # Directs to standard error
    
  done

