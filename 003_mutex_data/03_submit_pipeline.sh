#!/usr/bin/env bash

JOB_NAMES=(
  # "ACC"
  # "BLCA"
  # "BRCA"
  # "CESC"
  # "DLBC"
  # "ESCA"
  # "GBM"
  # "KICH"
  # "KIRC"
  # "KIRP"
  # "LGG"
  # "LUAD"
  # "LUSC"
  # "MESO"
  # "OV"
  # "PCPG"
  # "PRAD"
  # "SARC"
  # "SKCM"
  # "TGCT"
  # "THCA"
  # "THYM"
  # "UCEC"
  # "UCS"
  # "UVM"
  "PANCANg"
)

PREV_JOB_ID=""

for JOB_NAME in "${JOB_NAMES[@]}"; do
CONFIG=$(grep "^${JOB_NAME}" 03_config_pipeline.txt)
TIME=$(echo $CONFIG | awk '{print $2}')
MEM=$(echo $CONFIG | awk '{print $3}')

if [[ -z "$PREV_JOB_ID" ]]; then
JOB_ID=$(sbatch --parsable \
         --job-name=$JOB_NAME \
         --time=$TIME \
         --mem=$MEM \
         --partition=long \
         03_main_pipeline.sh "$JOB_NAME")
else
  JOB_ID=$(sbatch --parsable \
           --job-name=$JOB_NAME \
           --time=$TIME \
           --mem=$MEM \
           --partition=long \
           --dependency=afterany:$PREV_JOB_ID \
           03_main_pipeline.sh "$JOB_NAME")
fi

echo "Lanzado: $JOB_NAME -> job_id=$JOB_ID"
PREV_JOB_ID=$JOB_ID
done
