## 0. Setup, libraries, functions ----
### ... Paths
path <- here::here()
path_scripts <- file.path(path, "000_scripts/004_slmodels/004_004models")

### ... Functions
source(file.path(path_scripts, "04_000functions_04models.R"))

### ... Variables
args <- commandArgs(trailingOnly = TRUE)
params <- parse_args(args, required = c("cancer", "dsm", "model", "learner"))

cancer_type <- params$cancer
dsm_approach <- params$dsm
model_name <- params$model
ml_learner <- params$learner
useSR <- isTRUE(params$sr)
includeSR <- if (useSR) "SR_" else ""

if (!(dsm_approach %in% c("DSM1", "DSM2", "DSM3"))) { stop("Invalid dsm value: ", dsm_approach) }

### ... Class weights
weight_map <- list(W2  = c("0" = 1, "1" = 2),
                   W5  = c("0" = 1, "1" = 5),
                   W10 = c("0" = 1, "1" = 10))

## Read input 

weight_code <- if ("weight" %in% names(params) && params$weight != "") {
  params$weight
  } else {
    NULL
    }

if (!is.null(weight_code) && !(weight_code %in% names(weight_map))) {
  stop("Invalid weight code: ", weight_code)
  }

class_weights <- if (!is.null(weight_code)) {
  weight_map[[weight_code]]
  } else {
    NULL
    }

use_weights <- !is.null(class_weights)
weight_flag <- if (use_weights) weight_code else "notW"

## Message
message("Weight scheme: ", ifelse(use_weights, weight_code, "notW"))


### ... Run ID
slurm_id <- Sys.getenv("SLURM_JOB_ID", unset = NA)
timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")

run_id <- if (!is.na(slurm_id)) {
  paste0("job", slurm_id, "_", timestamp)
  } else {
    paste0("local_", timestamp)
    }

### ... DSM approach
if (dsm_approach == "DSM1") {
  dsm_cols = paste0("DSM1_CV", 1:5)
  } else {
    dsm_cols = paste0("DSM23_CV", 1:5)
    }


### ... Libraries
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(data.table))

suppressPackageStartupMessages(library(ranger))
suppressPackageStartupMessages(library(glmnet))
suppressPackageStartupMessages(library(foreach))
suppressPackageStartupMessages(library(doParallel))
suppressPackageStartupMessages(library(future))
suppressPackageStartupMessages(library(parallelly))

suppressPackageStartupMessages(library(mlr3))
suppressPackageStartupMessages(library(mlr3verse))
suppressPackageStartupMessages(library(mlr3learners))
# suppressPackageStartupMessages(library(mlr3measures))
suppressPackageStartupMessages(library(mlr3tuning))
suppressPackageStartupMessages(library(mlr3pipelines))
suppressPackageStartupMessages(library(paradox))

suppressPackageStartupMessages(library(caret))
suppressPackageStartupMessages(library(pROC))
suppressPackageStartupMessages(library(PRROC))
suppressPackageStartupMessages(library(ggplot2))

### ... Set values
set.seed(200)
thresholds <- seq(0.05, 0.9, by = 0.01)

### ... Evaluation metrics
measures_mlr3 <- list(msr("classif.acc"), msr("classif.auc"), msr("classif.prauc"),
                      msr("classif.precision", average = "macro"),
                      msr("classif.recall", average = "macro"),
                      msr("classif.fbeta", beta = 1, average = "macro"))

msr_names <- c("Accuracy", "ROC_AUC", "PR_AUC",
               "Precision_macro", "Recall_macro", "F1_macro")

### ... Messages
message("Run info:")
message("Cancer: ", cancer_type)
message("DSM: ", dsm_approach)
if (!is.null(model_name)) message("Model: ", model_name)

### ... Final paths
inputpath <- file.path(path, "004_slmodels", cancer_type, "02_dsmfeatures")
run_path <- build_model_path(base_path = path, cancer_type = cancer_type, approach = "FEATEX", dsm = dsm_approach, 
                             feature_model = model_name, learner = ml_learner, weight_flag = weight_flag,
                             run_id = run_id)

### ... Parallelization
nworkers <- min(5, parallelly::availableCores())
doParallel::registerDoParallel(nworkers)
message("Workers: ", nworkers)






## 1. Loading data ----
dsmfeatlabels <- readRDS(file.path(inputpath, paste0("DSMallfeats_", includeSR, cancer_type, ".rds")))
mutexcombinations <- readRDS(file.path(path, "004_slmodels", "datafiles", "mutex_combinations.rds")) %>% setDT()



## 2. Preparing data ----
mutexcombinations[, ("Var1_omics") := (str_count(Var1_m, "_")+1)]
mutexcombinations[, ("Var2_omics") := (str_count(Var2_m, "_")+1)]
mutexcombinations[, ("Number_omics") := (sprintf("%s-%s",Var1_omics,Var2_omics))]

### ... 2.1. Select features ----
### ... A. Baseline (+ATAC) models: 4
feats_dSL <- c("dSL_mutexGain", "dSL_correlexpr", "dSL_deaMut", "dSL_mutexMut", "dSL_mutexLoss", "pathsKR")
feats_base <- c("deaMut", "gain_VS_gain", "loss_VS_loss", "snv_VS_snv", "correlexpr", "pathscrgs")
feats_dSL_A  <- c(feats_dSL,  "ATACseqGI", "ATACseqPANCAN")
feats_base_A <- c(feats_base, "ATACseqGI", "ATACseqPANCAN")

### ... B. Single family models: 5
feats_DE <- c("deaGain", "deaLoss", "deaLossMet", "deaMet", "deaMut", "deaMutLoss", "deaMutMet", "deaMutMetLoss")
feats_P <- c("pathsKR", "pathsCP", "pathscrgs", "pathsCPcrgs", "pathsKRcrgs",
             "pathsKEGG", "pathsKEGG_MED", "pathsREACTOME", "pathsPID", "pathsBIOCARTA", "pathsWP",
             "pathsKEGGcrgs", "pathsKEGG_MEDcrgs", "pathsREACTOMEcrgs", "pathsPIDcrgs",
             "pathsBIOCARTAcrgs", "pathsWPcrgs")
feats_A <- c("ATACseqGI", "ATACseqPANCAN")
feats_M <- mutexcombinations$Comparison
feats_C   <- "correlexpr"

### ... C. Different MUTEX subsets: 8
MUTEX_groups <- list(
  MUTEX_all = unique(mutexcombinations$Comparison),
  MUTEX_1vs1 = mutexcombinations %>% filter(Number_omics == "1-1") %>% pull(Comparison) %>% unique(),
  MUTEX_4vs4 = mutexcombinations %>% filter(Number_omics == "4-4") %>% pull(Comparison) %>% unique(),
  MUTEX_4vs1 = mutexcombinations %>% filter(Number_omics == "4-1") %>% pull(Comparison) %>% unique(),

  MUTEX_sUU = mutexcombinations %>% filter(Number_omics == "1-1") %>%
    filter(Set %in% c("U_U", "U_O, U_U", "O_O, O_U, U_O, U_U", "O_U, U_U")) %>%
    pull(Comparison) %>% unique(),
  
  MUTEX_sOO = mutexcombinations %>% filter(Number_omics == "1-1") %>%
    filter(Set %in% c("O_O", "O_O, O_U", "O_O, O_U, U_O, U_U", "O_O, U_O")) %>%
    pull(Comparison) %>% unique(),
  
  MUTEX_sUO = mutexcombinations %>% filter(Number_omics == "1-1") %>%
    filter(Set %in% c("U_O", "O_O, U_O", "O_O, O_U, U_O, U_U", "U_O, U_U")) %>%
    pull(Comparison) %>% unique(),
  
  MUTEX_sOU = mutexcombinations %>% filter(Number_omics == "1-1") %>%
    filter(Set %in% c("O_U", "O_U, U_U", "O_O, O_U, U_O, U_U", "O_O, O_U")) %>%
    pull(Comparison) %>% unique())


### ... 2.2. Define models: 46 ----
feature_models <- list(
  ## BASELINES: 4
  M0_dSL  = feats_dSL,
  M0_base = feats_base,
  M0_dSL_A = feats_dSL_A,
  M0_base_A = feats_base_A,
  
  ## 1 FAMILY: 5
  M1_DE = feats_DE,
  M1_P = feats_P,
  M1_A = feats_A,
  M1_M = feats_M,
  M1_C = feats_C,
  
  ## 2 FAMILIES: 10
  M2_DE_P = combine(feats_DE, feats_P),
  M2_DE_A = combine(feats_DE, feats_A),
  M2_DE_M = combine(feats_DE, feats_M),
  M2_DE_C = combine(feats_DE, feats_C),
  
  M2_P_A = combine(feats_P, feats_A),
  M2_P_M = combine(feats_P, feats_M),
  M2_P_C = combine(feats_P, feats_C),
  
  M2_A_M = combine(feats_A, feats_M),
  M2_A_C = combine(feats_A, feats_C),
  
  M2_M_C = combine(feats_M, feats_C),
  
  ## 3 FAMILIES: 10
  M3_DE_P_A = combine(feats_DE, feats_P, feats_A),
  M3_DE_P_M = combine(feats_DE, feats_P, feats_M),
  M3_DE_P_C = combine(feats_DE, feats_P, feats_C),
  
  M3_DE_A_M = combine(feats_DE, feats_A, feats_M),
  M3_DE_A_C = combine(feats_DE, feats_A, feats_C),
  M3_DE_M_C = combine(feats_DE, feats_M, feats_C),
  
  M3_P_A_M = combine(feats_P, feats_A, feats_M),
  M3_P_A_C = combine(feats_P, feats_A, feats_C),
  M3_P_M_C = combine(feats_P, feats_M, feats_C),
  
  M3_A_M_C = combine(feats_A, feats_M, feats_C),
  
  ## 4 FAMILIES: 5
  M4_noDE = combine(feats_P, feats_A, feats_M, feats_C),
  M4_noP = combine(feats_DE, feats_A, feats_M, feats_C),
  M4_noA = combine(feats_DE, feats_P, feats_M, feats_C),
  M4_noM = combine(feats_DE, feats_P, feats_A, feats_C),
  M4_noC = combine(feats_DE, feats_P, feats_A, feats_M),
  
  ## ALL: 1
  M5_ALL = combine(feats_DE, feats_P, feats_A, feats_M, feats_C))

feature_models_mutex <- list(
  ## MUTEX: 3+4 = 7
  M6_MUTEX_1vs1 = MUTEX_groups$MUTEX_1vs1,
  M6_MUTEX_4vs4 = MUTEX_groups$MUTEX_4vs4,
  M6_MUTEX_4vs1 = MUTEX_groups$MUTEX_4vs1,
  
  M6_MUTEX_sUU = MUTEX_groups$MUTEX_sUU,
  M6_MUTEX_sOO = MUTEX_groups$MUTEX_sOO,
  M6_MUTEX_sUO = MUTEX_groups$MUTEX_sUO,
  M6_MUTEX_sOU = MUTEX_groups$MUTEX_sOU,
  
  ## ALL (subMUTEX): 7
  M7_ALL_M_1vs1 = combine(feats_DE, feats_P, feats_A, MUTEX_groups$MUTEX_1vs1, feats_C),
  M7_ALL_M_4vs4 = combine(feats_DE, feats_P, feats_A, MUTEX_groups$MUTEX_4vs4, feats_C),
  M7_ALL_M_4vs1 = combine(feats_DE, feats_P, feats_A, MUTEX_groups$MUTEX_4vs1, feats_C),
  
  M7_ALL_M_sUU = combine(feats_DE, feats_P, feats_A, MUTEX_groups$MUTEX_sUU, feats_C),
  M7_ALL_M_sOO = combine(feats_DE, feats_P, feats_A, MUTEX_groups$MUTEX_sOO, feats_C),
  M7_ALL_M_sUO = combine(feats_DE, feats_P, feats_A, MUTEX_groups$MUTEX_sUO, feats_C),
  M7_ALL_M_sOU = combine(feats_DE, feats_P, feats_A, MUTEX_groups$MUTEX_sOU, feats_C))

feature_models <- c(feature_models, feature_models_mutex)

if (!(model_name %in% names(feature_models))) { stop("Unknown feature model: ", model_name) }


### ... 2.3. Models mlr3 setting ----
selected_features <- feature_models[[model_name]]
measure <- msr("classif.prauc")

message("Feature model: ", model_name)
message("ML learner: ", ml_learner)
message("Number of features: ", length(selected_features))
message("Tuning metric: PRAUC")

### ... 2.4. Tasks and Autotuner ----
message("Building task and autotuner")

tasks <- build_dsm_tasks(df = dsmfeatlabels, selected_features = selected_features,
                         dsm_cols = dsm_cols, dsm_mode = dsm_approach)

autotuners <- build_autotuners(learner_id = ml_learner, nfolds = length(dsm_cols), measure = measure, 
                               use_weights = use_weights, class_weights = class_weights)

for (i in seq_along(tasks)) {
  cat("\nCV:", names(tasks)[i], "\n")
  print(table(tasks[[i]]$data(cols = "split_dsm")))
  print(table(tasks[[i]]$data(cols = "myclass")))
  }



## 3. Running models ----
message("Running model")
results <- train_dsm_models(tasks, autotuners, dsm_approach)

results$tuned_models <- clean_cv_names(results$tuned_models)
results$preds_train <- clean_cv_names(results$preds_train)
results$preds_test <- clean_cv_names(results$preds_test)

message("Saving model...")
save_dsm_object(results, run_path, "model", paste0("trained_model_", dsm_approach))

### ... 3.1. Quick evaluation
for (i in seq_along(results$preds_test)) {
  
  cat("\n============================\n")
  cat("CV:", names(results$preds_test)[i], "\n")
  cat("Metrics: PRAUC + Precision\n")
  
  prauc <- results$preds_test[[i]]$score(msr("classif.prauc"))
  prec  <- results$preds_test[[i]]$score(msr("classif.precision"))
  
  cat("PRAUC    :", round(prauc, 4), "\n")
  cat("Precision:", round(prec, 4), "\n")
}



## 4. Results ----
message("Evaluating results")
# truth_ref <- data.table(row_id = results$preds_test[[1]]$.row,  # or your equivalent id
#                         Actual = results$preds_test[[1]]$truth)

### ... 4.1. Main evaluation ----
eval_full <- compute_eval_metrics_cv(results, measures_mlr3, msr_names, dsm_approach, thresholds)


### ... 4.2. Prediction table ----
pred_dt <- build_test_prediction_table(results$preds_test, dsm_approach)


### ... 4.3. Optimal thresholds ----
opt_thresh_f1 <- eval_full$f1_opt_test$threshold
opt_thresh_pr <- eval_full$pr_opt_test$threshold
high_prec <- select_high_precision_threshold(pred_dt, min_precision = 0.9)

thresholds_dt <- data.table(Type = c("F1_opt", "PR_opt", "HP_opt"),
                            Threshold = c(eval_full$f1_opt_test$threshold,
                                          eval_full$pr_opt_test$threshold,
                                          if (!is.null(high_prec)) high_prec$threshold else NA))

### ... 4.4. Build evaluation report ----
eval_report <- build_eval_report_table(
  cancer = cancer_type, dsm = dsm_approach, approach = "FEATEX", feature_model = model_name, learner = ml_learner,
  n_features = length(selected_features), weight = weight_flag, tmsr = "PRAUC",
  metrics_dt = eval_full$msr_test, f1_opt = eval_full$f1_opt_test, pr_opt = eval_full$pr_opt_test, high_prec = high_prec)



### ... 4.5. Save all evaluation results ----
save_dsm_object(eval_full$msr_test, run_path, "evaluation/metrics", paste0("cv_metrics_", dsm_approach))
save_dsm_object(eval_report, run_path, "evaluation/metrics", paste0("summary_table_", dsm_approach))

save_dsm_object(eval_full$f1_opt_test, run_path, "evaluation/thresholds", paste0("f1_optimal_", dsm_approach))
save_dsm_object(eval_full$pr_opt_test, run_path, "evaluation/thresholds", paste0("pr_optimal_", dsm_approach))
save_dsm_object(thresholds_dt, run_path, "evaluation/thresholds", paste0("threshold_summary_", dsm_approach))

if (!is.null(high_prec)) {
  save_dsm_object(high_prec, run_path, "evaluation/thresholds", paste0("high_precision_", dsm_approach))
}


### ... 4.6. Confusion matrices ----
## Calculate confusion matrices from all thresholds
conf_test <- confusion_from_probs(pred_dt, threshold = 0.5)
conf_f1   <- confusion_from_probs(pred_dt, threshold = opt_thresh_f1)
conf_pr   <- confusion_from_probs(pred_dt, threshold = opt_thresh_pr)

conf_hp <- if (!is.null(high_prec)) {
  confusion_from_probs(pred_dt, high_prec$threshold)
} else NULL


## Combine all matrices in one list
conf_long <- rbindlist(
  list(cbind(conf_test, Type = "default"),
       cbind(conf_f1, Type = "f1_opt"),
       cbind(conf_pr, Type = "pr_opt"),
       if (!is.null(conf_hp)) cbind(conf_hp, Type = "high_precision")),
  fill = TRUE)

truth_totals <- conf_long[, .(Total = sum(Count)), by = .(Type, Actual)]
stopifnot(length(unique(truth_totals[Actual == 0, Total])) == 1,
          length(unique(truth_totals[Actual == 1, Total])) == 1)

save_dsm_object(conf_long, run_path, "evaluation/confusion", paste0("confusions_", dsm_approach))


### ... 4.7. Importance ----
imp_raw <- extract_feature_importance(results, dsm_approach, learner_id = ml_learner)
imp_summary <- aggregate_importance(imp_raw)

save_dsm_object(imp_raw, run_path, "importance", paste0("raw_per_fold_", dsm_approach))
save_dsm_object(imp_summary, run_path, "importance", paste0("summary_", dsm_approach))






## 5. Metadata ----
save_run_metadata(run_path,
                  list(
                    ## IDENTIFICATION
                    Cancer = cancer_type,
                    DSM = dsm_approach,
                    Approach = "FEATEX",
                    
                    ## MODEL DEFINITION
                    FeatureModel = model_name,
                    TotalFeatures = length(selected_features),
                    Learner = ml_learner,
                    Weight = weight_flag,
                    
                    ## TRAINING
                    TuneMSR = "PRAUC",
                    
                    ## RUN INFO
                    run_id = run_id,
                    slurm_job_id = slurm_id,
                    timestamp = Sys.time()))



message("Results saved in: ", run_path)

gc()
