#!/usr/bin/env bash

ARACNE_JAR=${ARACNE_JAR:-aracne.jar}


### ========================= ARACNe COEXPR network ===========================
### 1. Consolidates bootstrap networks into one final network
### 2. Saves consolidated network.txt
### 3. Removes intermediate bootstrap files

cancer=$CANCER_TYPE

echo "Running COEXPR-ARACNE NETWORK CONSOLIDATION for "$cancer""
echo "error_file: running ARACNE NETWORK CONSOLIDATION for "$cancer"" >&2 # Directs to standard error
  
printf " ----------- 1. CONSOLIDATE ---------------- \n "

java -Xmx100G -jar "$ARACNE_JAR" \
-o /coexpr_outFolder_${cancer} --consolidate --threads $SLURM_CPUS_PER_TASK

printf " ------------ 2. SAVE FINAL NETWORK --------------- \n"
cp /coexpr_outFolder_${cancer}/network.txt \
/004_slmodels/${cancer}/01_features_results/COEXPR/coexpr_network_${cancer}.txt

printf " ------------ 3. Remove bootstraps ---------------- \n"
if [ -f /004_slmodels/${cancer}/01_features_results/COEXPR/coexpr_network_${cancer}.txt ]
then
   echo "Network found"
   rm /coexpr_outFolder_${cancer}/bootstrapNetwork_*.txt
fi
    
echo "Finished COEXPR-ARACNE network for $cancer"
echo "error_file: finished COEXPR-ARACNE network for $cancer" >&2 # Directs to standard error
    
echo "All done with COEXPR-ARACNE"
echo "error_file: All done with COEXPR-ARACNE" >&2 # Directs to standard error

