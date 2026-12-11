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
run_path <- build_model_path(base_path = path, cancer_type = cancer_type, approach = "EPIGEN", dsm = dsm_approach, 
                             feature_model = model_name, learner = ml_learner, weight_flag = "notW",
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

feats_DEA <- c("deaGain", "deaLoss", "deaLossMet", "deaMet", "deaMut", "deaMutLoss", "deaMutMet", "deaMutMetLoss")

### ... 2.1. Select features ----
### ... A. Epigenomic
DEA_met <- grep("Met", feats_DEA, value = TRUE)
MUTEX_met <- grep("met", mutexcombinations$Comparison, value = TRUE)
PATH_crg <- "pathscrgs"
ATAC <- c("ATACseqGI", "ATACseqPANCAN")

### ... B. Genomic
DEA_nomet <- setdiff(feats_DEA, DEA_met)
MUTEX_nomet <- mutexcombinations[!grepl("met", Comparison), Comparison]
PATH_kr <- "pathsKR"
PATH_cp <- "pathsCP"
PATH_k <- "pathsKEGG"
PATH_km <- "pathsKEGG_MED"
PATH_r <- "pathsREACTOME"
PATH_pid <- "pathsPID"
PATH_bc <- "pathsBIOCARTA"
PATH_wp <- "pathsWP"

PATH_GEN_small <- c(PATH_k, PATH_pid, PATH_bc)
PATH_GEN_large <- c(PATH_wp, PATH_kr, PATH_km, PATH_r, PATH_cp)

### ... C. Hybrid
PATH_cpcrg <- "pathsCPcrgs"
PATH_krcrgs <- "pathsKRcrgs"
PATH_kcrgs <- "pathsKEGGcrgs"
PATH_kmcrgs <- "pathsKEGG_MEDcrgs"
PATH_rcrgs <- "pathsREACTOMEcrgs"
PATH_pidcrgs <- "pathsPIDcrgs"
PATH_bccrgs <- "pathsBIOCARTAcrgs"
PATH_wpcrgs <- "pathsWPcrgs"

PATH_HYB_small <- c(PATH_kcrgs, PATH_pidcrgs, PATH_bccrgs)
PATH_HYB_large <- c(PATH_wpcrgs, PATH_krcrgs, PATH_kmcrgs, PATH_rcrgs, PATH_cpcrg)

### ... D. Others
COEXPR <- "correlexpr"
MUTEX_metexpr <- mutexcombinations[grepl("met", Comparison) & grepl("over|under", Comparison), Comparison]
MUTEX_no_metexpr <- mutexcombinations[!grepl("met", Comparison) & grepl("over|under", Comparison), Comparison]



### ... 2.2. Define models: 40 ----
feature_models <- list(
  ## BASELINES: 3
  GEN_basic_cp = combine(DEA_nomet, MUTEX_nomet, PATH_cp),
  GEN_basic_kr = combine(DEA_nomet, MUTEX_nomet, PATH_kr),
  EPI_basic = combine(DEA_met, MUTEX_met, PATH_crg, ATAC),
  # EPI_basic_cp = combine(DEA_met, MUTEX_met, PATH_cpcrg, ATAC),

  ## BASELINE + COEXPR: 3
  GEN_coexpr_cp = combine(DEA_nomet, MUTEX_nomet, PATH_cp, COEXPR),
  GEN_coexpr_kr = combine(DEA_nomet, MUTEX_nomet, PATH_kr, COEXPR),
  EPI_coexpr = combine(DEA_met, MUTEX_met, PATH_crg, ATAC, COEXPR),
  # EPI_coexpr_cp = combine(DEA_met, MUTEX_met, PATH_cpcrg, ATAC, COEXPR),
    
  ## EXPRESSION: 3
  GEN_expr_cp = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp),
  GEN_expr_kr = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr),
  EPI_expr = combine(DEA_met, MUTEX_metexpr, PATH_crg, ATAC),
  # EPI_expr_cp = combine(DEA_met, MUTEX_metexpr, PATH_cpcrg, ATAC),
  
  ## EXPRESSION + COEXPR: 3
  GEN_expr_cp_coexpr = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, COEXPR),
  GEN_expr_kr_coexpr = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, COEXPR),
  EPI_expr_coexpr = combine(DEA_met, MUTEX_metexpr, PATH_crg, ATAC, COEXPR),
  # EPI_expr_cp_coexpr = combine(DEA_met, MUTEX_metexpr, PATH_cpcrg, ATAC, COEXPR),
    
  ## FULL EPI: 1
  EPI_full = combine(DEA_met, MUTEX_met, MUTEX_metexpr, PATH_crg, ATAC, COEXPR),
  
  ## METHYLATION: 4
  GEN_nomet = combine(DEA_nomet, MUTEX_nomet),
  GEN_no_metexpr = combine(DEA_nomet, MUTEX_no_metexpr),
  EPI_met = combine(DEA_met, MUTEX_met),
  EPI_metexpr = combine(DEA_met, MUTEX_metexpr),
  
  ## PATHWAY-FREE COEXPR: 2
  GEN_coexpr = combine(DEA_nomet, MUTEX_nomet, COEXPR),
  GEN_expr_coexpr = combine(DEA_nomet, MUTEX_no_metexpr, COEXPR),
  
  ## EPIGENOMIC FAMILIES: 3
  GEN_mutex_no_metexpr = MUTEX_no_metexpr,
  EPI_mutex_metexpr = MUTEX_metexpr,
  EPI_crgs = PATH_crg,
  
  ## PATH: 4
  GEN_path_small = PATH_GEN_small,
  GEN_path_large = PATH_GEN_large,
  HYB_path_small = PATH_HYB_small,
  HYB_path_large = PATH_HYB_large,
  
  ## PATH BASELINES: 4
  GEN_basic_small = combine(DEA_nomet, MUTEX_nomet, PATH_GEN_small),
  GEN_basic_large = combine(DEA_nomet, MUTEX_nomet, PATH_GEN_large),
  HYB_basic_small = combine(DEA_nomet, MUTEX_nomet, PATH_HYB_small),
  HYB_basic_large = combine(DEA_nomet, MUTEX_nomet, PATH_HYB_large),

  ## PATH BASELINES + COEXPR: 4
  GEN_coexpr_small = combine(DEA_nomet, MUTEX_nomet, PATH_GEN_small, COEXPR),
  GEN_coexpr_large = combine(DEA_nomet, MUTEX_nomet, PATH_GEN_large, COEXPR),
  HYB_coexpr_small = combine(DEA_nomet, MUTEX_nomet, PATH_HYB_small, COEXPR),
  HYB_coexpr_large = combine(DEA_nomet, MUTEX_nomet, PATH_HYB_large, COEXPR),

  ## PATH EXPRESSION: 4
  GEN_expr_small = combine(DEA_nomet, MUTEX_no_metexpr, PATH_GEN_small),
  GEN_expr_large = combine(DEA_nomet, MUTEX_no_metexpr, PATH_GEN_large),
  HYB_expr_small = combine(DEA_nomet, MUTEX_no_metexpr, PATH_HYB_small),
  HYB_expr_large = combine(DEA_nomet, MUTEX_no_metexpr, PATH_HYB_large),
  
  ## PATH EXPRESSION + COEXPR: 4
  GEN_expr_small_coexpr = combine(DEA_nomet, MUTEX_no_metexpr, PATH_GEN_small, COEXPR),
  GEN_expr_large_coexpr = combine(DEA_nomet, MUTEX_no_metexpr, PATH_GEN_large, COEXPR),
  HYB_expr_small_coexpr = combine(DEA_nomet, MUTEX_no_metexpr, PATH_HYB_small, COEXPR),
  HYB_expr_large_coexpr = combine(DEA_nomet, MUTEX_no_metexpr, PATH_HYB_large, COEXPR)
  )
  # DEA_met,
  # MUTEX_met, 
  # DEA_nomet,
  # MUTEX_nomet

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

autotuners <- build_autotuners(learner_id = ml_learner, nfolds = length(dsm_cols), measure = measure)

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
  cancer = cancer_type, dsm = dsm_approach, approach = "EPIGEN", feature_model = model_name, learner = ml_learner,
  n_features = length(selected_features), weight = "notW", tmsr = "PRAUC",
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
                    Approach = "EPIGEN",
                    
                    ## MODEL DEFINITION
                    FeatureModel = model_name,
                    TotalFeatures = length(selected_features),
                    Learner = ml_learner,
                    Weight = "notW",
                    
                    ## TRAINING
                    TuneMSR = "PRAUC",
                    
                    ## RUN INFO
                    run_id = run_id,
                    slurm_job_id = slurm_id,
                    timestamp = Sys.time()))



message("Results saved in: ", run_path)

gc()
