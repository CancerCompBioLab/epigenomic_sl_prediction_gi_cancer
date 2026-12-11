#!/usr/bin/env bash

JOB_NAMES=(
  # "ACC"
  # "BLCA"
  # "BRCA"
  # "CESC"
  # "CHOL"
  # "COAD"
  # "DLBC"
  # "ESCA"
  # "ESCA_AC"
  # "ESCA_SCC"
  # "GBM"
  # "HNSC"
  # "KICH"
  # "KIRC"
  # "KIRP"
  # "LGG"
  # "LIHC"
  # "LUAD"
  # "LUSC"
  # "MESO"
  # "OV"
  # "PAAD"
  # "PCPG"
  # "PRAD"
  # "READ"
  # "SARC"
  # "SKCM"
  # "TGCT"
  # "THCA"
  # "THYM"
  # "UCEC"
  # "UCS"
  # "UVM"
  "PANCAN"
)

PREV_JOB_ID=""

for JOB_NAME in "${JOB_NAMES[@]}"; do
CONFIG=$(grep "^${JOB_NAME}" 02_config_pipeline.txt)
TIME=$(echo $CONFIG | awk '{print $2}')
MEM=$(echo $CONFIG | awk '{print $3}')

if [[ -z "$PREV_JOB_ID" ]]; then
JOB_ID=$(sbatch --parsable \
         --job-name=$JOB_NAME \
         --time=$TIME \
         --mem=$MEM \
         --partition=highmem \
         02_main_pipeline.sh "$JOB_NAME")
else
  JOB_ID=$(sbatch --parsable \
           --job-name=$JOB_NAME \
           --time=$TIME \
           --mem=$MEM \
           --partition=highmem \
           --dependency=afterany:$PREV_JOB_ID \
           02_main_pipeline.sh "$JOB_NAME")
fi

echo "Lanzado: $JOB_NAME -> job_id=$JOB_ID"
PREV_JOB_ID=$JOB_ID
done
