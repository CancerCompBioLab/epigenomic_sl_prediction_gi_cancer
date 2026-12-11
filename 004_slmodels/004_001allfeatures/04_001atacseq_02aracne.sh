#!/usr/bin/env bash

ARACNE_JAR=${ARACNE_JAR:-aracne.jar}

echo "===== PANCAN =====\n"
echo "Running ATAC-ARACNE BOOTSTRAPS"
echo "error_file: running ATAC-ARACNE BOOTSTRAPS" >&2 # Directs to standard error

java -Xmx50G -jar "$ARACNE_JAR" \
-e /atacseq_pancan_outFolder/expr_crgs_pancan.txt \
-d /atacseq_pancan_outFolder/atac_log2norm_pancan.txt \
-o /atacseq_pancan_outFolder/ \
--tfs /atacseq_pancan_outFolder/crgs_pancan.txt \
--pvalue 1E-8 --seed 1 --calculateThreshold

echo  "threshold calculated"

echo  "bootstraps calculation"

for i in {1..500}
  do

    echo "== Bootstraps calculation $i == \n"

    java -Xmx100G -jar "$ARACNE_JAR" \
    -e /atacseq_pancan_outFolder/expr_crgs_pancan.txt \
    -d /atacseq_pancan_outFolder/atac_log2norm_pancan.txt \
    -o /atacseq_pancan_outFolder/ \
    --tfs /atacseq_pancan_outFolder/crgs_pancan.txt \
    --pvalue 1E-8 --seed $i --threads $SLURM_CPUS_PER_TASK

  done

echo "\n end bootstraps \n"
echo " ----------- CONSOLIDATE ---------------- \n "

java -Xmx100G -jar "$ARACNE_JAR" \
-o /atacseq_pancan_outFolder/ --consolidate --threads $SLURM_CPUS_PER_TASK

echo " ------------ Remove bootstraps ---------------- \n"

rm /atacseq_pancan_outFolder/bootstrapNetwork_*.txt

echo "Finished ATAC-ARACNE PANCAN"
echo "error_file: finished ATAC-ARACNE PANCAN" >&2 # Directs to standard error




echo "===== GASTROINTESTINAL =====\n"
echo "Running ATAC-ARACNE BOOTSTRAPS"
echo "error_file: running ATAC-ARACNE BOOTSTRAPS" >&2 # Directs to standard error

java -Xmx50G -jar "$ARACNE_JAR" \
-e /atacseq_gi_outFolder/expr_crgs_gi.txt \
-d /atacseq_gi_outFolder/atac_log2norm_gi.txt \
-o /atacseq_gi_outFolder/ \
--tfs /atacseq_gi_outFolder/crgs_gi.txt \
--pvalue 1E-8 --seed 1 --calculateThreshold

echo  "threshold calculated"

echo  "bootstraps calculation"

for i in {1..500}
  do

    echo "== Bootstraps calculation $i == \n"

    java -Xmx100G -jar "$ARACNE_JAR" \
    -e /atacseq_gi_outFolder/expr_crgs_gi.txt \
    -d /atacseq_gi_outFolder/atac_log2norm_gi.txt \
    -o /atacseq_gi_outFolder/ \
    --tfs /atacseq_gi_outFolder/crgs_gi.txt \
    --pvalue 1E-8 --seed $i --threads $SLURM_CPUS_PER_TASK

  done

echo "\n end bootstraps \n"
echo " ----------- CONSOLIDATE ---------------- \n "
    
java -Xmx100G -jar "$ARACNE_JAR" \
-o /atacseq_gi_outFolder/ --consolidate --threads $SLURM_CPUS_PER_TASK
      
echo " ------------ Remove bootstraps ---------------- \n"

rm /atacseq_gi_outFolder/bootstrapNetwork_*.txt
  
echo "Finished ATAC-ARACNE GI"
echo "error_file: finished ATAC-ARACNE GI" >&2 # Directs to standard error


