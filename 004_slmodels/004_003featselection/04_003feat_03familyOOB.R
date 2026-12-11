## 0. Setup, libraries, functions ----
### ... Paths
path <- here::here()
path_scripts <- file.path(path, "000_scripts/004_slmodels/004_003featselection")

### ... Functions
source(file.path(path_scripts, "04_000functions_03featselection.R"))

### ... Input arguments
args <- commandArgs(trailingOnly = TRUE)
params <- parse_args(args, required = c("cancer"), defaults = list(dsm = "DSM3"))

cancer_type <- params$cancer
dsm_approach <- params$dsm
useSR <- isTRUE(params$sr)
includeSR <- if (useSR) "SR_" else ""

if (!(dsm_approach %in% c("DSM1", "DSM2", "DSM3"))) { stop("Invalid dsm value: ", dsm_approach) }

### ... Libraries
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(ranger))
suppressPackageStartupMessages(library(foreach))
suppressPackageStartupMessages(library(doParallel))
suppressPackageStartupMessages(library(ggplot2))

### ... Run configuration
set.seed(200)
cpus_allocated <- as.numeric(Sys.getenv("SLURM_CPUS_PER_TASK", 1)) # CPUs allocated by SLURM
nworkers <- min(5, cpus_allocated) # We never need more workers than folds (5)

message(nworkers)
registerDoParallel(nworkers)

### ... Input/Output directories
inputpath <- file.path(path, "004_slmodels", cancer_type)
featpath <- file.path(path, "004_slmodels", cancer_type, "03_featselection")
fullpath  <- file.path(featpath, "oob_error")
dir.create(fullpath, recursive = TRUE, showWarnings = FALSE)

### ... ?
weight_map <- list(notW = NULL,
                   W2 = c("0" = 1, "1" = 2),
                   W5 = c("0" = 1, "1" = 5),
                   W10 = c("0" = 1, "1" = 10))

weight_paths <- lapply(names(weight_map), function(w) {
  p <- file.path(fullpath, w)
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
  return(p)
})

names(weight_paths) <- names(weight_map)

### ... Set values
ntrees_vec <- c(50, 100, 150, 200, 250, 300, 350, 400, 450, 500)
cv_colors <- c("1" = "#148FAF", "2" = "#DB884C", "3" = "#5064C2", "4" = "#838F68", "5" = "#7997B0")
family_colors <- c(baseline = "#7D705C", "1_family" = "#AF2100", "2_families" = "#FFCB39",
                   "3_families" = "#26DE97", "4_families" = "#6DA314", ALL = "#30123B")





## 1. Loading data ----
mutexcombinations <- readRDS(file.path(path, "004_slmodels", "datafiles", "mutex_combinations.rds")) %>% setDT()
dsmfeatlabels <- readRDS(file.path(inputpath, "02_dsmfeatures", paste0("DSMallfeats_", includeSR, cancer_type, ".rds"))) %>% setDT()

if (dsm_approach == "DSM1") {
  dsm_cols = paste0("DSM1_CV", 1:5)
  } else {
    dsm_cols = paste0("DSM23_CV", 1:5)
    }



## 2. Preparing data ----
### ... 2.1. Select features ----
### ... A. Baseline (+ATAC) models: 4
feats_dSL <- c("dSL_mutexGain", "dSL_correlexpr", "dSL_deaMut", "dSL_mutexMut", "dSL_mutexLoss", "pathsKR")
feats_base <- c("deaMut", "gain_VS_gain", "loss_VS_loss", "snv_VS_snv", "correlexpr", "pathsCPcrgs")

feats_dSL_A  <- c(feats_dSL,  "ATACseqGI", "ATACseqPANCAN")
feats_base_A <- c(feats_base, "ATACseqGI", "ATACseqPANCAN")

### ... B. Single family models: 5
feats_1_DE <- c("deaGain", "deaLoss", "deaLossMet", "deaMet", "deaMut", "deaMutLoss", "deaMutMet", "deaMutMetLoss")
feats_1_P <- c("pathsKR", "pathsCP", "pathscrgs", "pathsCPcrgs", "pathsKRcrgs",
               "pathsKEGG", "pathsKEGG_MED", "pathsREACTOME", "pathsPID", "pathsBIOCARTA", "pathsWP",
               "pathsKEGGcrgs", "pathsKEGG_MEDcrgs", "pathsREACTOMEcrgs", "pathsPIDcrgs",
               "pathsBIOCARTAcrgs", "pathsWPcrgs")
feats_1_A <- c("ATACseqGI", "ATACseqPANCAN")
feats_1_M <- mutexcombinations$Comparison
feats_1_C   <- "correlexpr"

### ... C. 2-families models: 10
feats_2_DE_P <- c(feats_1_DE, feats_1_P)
feats_2_DE_A <- c(feats_1_DE, feats_1_A)
feats_2_DE_M <- c(feats_1_DE, feats_1_M)
feats_2_DE_C <- c(feats_1_DE, feats_1_C)

feats_2_P_A  <- c(feats_1_P, feats_1_A)
feats_2_P_M  <- c(feats_1_P, feats_1_M)
feats_2_P_C  <- c(feats_1_P, feats_1_C)

feats_2_A_M  <- c(feats_1_A, feats_1_M)
feats_2_A_C  <- c(feats_1_A, feats_1_C)

feats_2_M_C  <- c(feats_1_M, feats_1_C)

### ... D. 3-families models: 10
feats_3_DE_P_A <- c(feats_1_DE, feats_1_P, feats_1_A)
feats_3_DE_P_M <- c(feats_1_DE, feats_1_P, feats_1_M)
feats_3_DE_P_C <- c(feats_1_DE, feats_1_P, feats_1_C)

feats_3_DE_A_M <- c(feats_1_DE, feats_1_A, feats_1_M)
feats_3_DE_A_C <- c(feats_1_DE, feats_1_A, feats_1_C)

feats_3_DE_M_C <- c(feats_1_DE, feats_1_M, feats_1_C)

feats_3_P_A_M  <- c(feats_1_P, feats_1_A, feats_1_M)
feats_3_P_A_C  <- c(feats_1_P, feats_1_A, feats_1_C)

feats_3_P_M_C  <- c(feats_1_P, feats_1_M, feats_1_C)

feats_3_A_M_C  <- c(feats_1_A, feats_1_M, feats_1_C)

### ... E. 4-families models: 5
feats_4_noDE <- c(feats_1_P, feats_1_A, feats_1_M, feats_1_C)
feats_4_noP  <- c(feats_1_DE, feats_1_A, feats_1_M, feats_1_C)
feats_4_noA  <- c(feats_1_DE, feats_1_P, feats_1_M, feats_1_C)
feats_4_noM  <- c(feats_1_DE, feats_1_P, feats_1_A, feats_1_C)
feats_4_noC  <- c(feats_1_DE, feats_1_P, feats_1_A, feats_1_M)

### ... F. ALL families model: 1
feats_5_ALL <- c(feats_1_DE, feats_1_P, feats_1_A, feats_1_M, feats_1_C)

### ... 2.2. List all models ----
feature_models <- list(
  
  ## BASELINES
  dSL    = feats_dSL,
  base   = feats_base,
  dSL_A  = feats_dSL_A,
  base_A = feats_base_A,
  
  ## 1 FAMILY
  DE = feats_1_DE,
  P  = feats_1_P,
  A  = feats_1_A,
  M  = feats_1_M,
  C  = feats_1_C,
  
  ## 2 FAMILIES
  DE_P = feats_2_DE_P,
  DE_A = feats_2_DE_A,
  DE_M = feats_2_DE_M,
  DE_C = feats_2_DE_C,
  P_A  = feats_2_P_A,
  P_M  = feats_2_P_M,
  P_C  = feats_2_P_C,
  A_M  = feats_2_A_M,
  A_C  = feats_2_A_C,
  M_C  = feats_2_M_C,
  
  ## 3 FAMILIES
  DE_P_A = feats_3_DE_P_A,
  DE_P_M = feats_3_DE_P_M,
  DE_P_C = feats_3_DE_P_C,
  DE_A_M = feats_3_DE_A_M,
  DE_A_C = feats_3_DE_A_C,
  DE_M_C = feats_3_DE_M_C,
  P_A_M  = feats_3_P_A_M,
  P_A_C  = feats_3_P_A_C,
  P_M_C  = feats_3_P_M_C,
  A_M_C  = feats_3_A_M_C,
  
  ## 4 FAMILIES
  noDE = feats_4_noDE,
  noP  = feats_4_noP,
  noA  = feats_4_noA,
  noM  = feats_4_noM,
  noC  = feats_4_noC,
  
  ## ALL
  ALL = feats_5_ALL
  )



## 3. Running ----
oob_results_all <- lapply(names(weight_map), function(w) {
  
  weightspath <- weight_paths[[w]]
  
  message("Running OOB for weight: ", w)
  
  results_w <- lapply(names(feature_models), function(fname) {
    
    run_oob_for_family(family_name = fname, family_features = feature_models[[fname]], df = dsmfeatlabels, 
                       dsm_cols = dsm_cols, ntrees_vec = ntrees_vec, seed0 = 1000, class_weights = weight_map[[w]])
    })
  
  names(results_w) <- names(feature_models)
  return(results_w)
})

names(oob_results_all) <- names(weight_map)



## 4. Plotting ----
for (w in names(oob_results_all)) {
  
  message("Processing + saving weight: ", w)
  
  ### ... Paths
  weightspath <- weight_paths[[w]]
  
  ### ... Extract results
  res_w <- oob_results_all[[w]]
  
  ### ... Tidy
  tidy_w <- bind_rows(lapply(names(res_w), function(model_name) {
    
    as.data.frame(res_w[[model_name]]) %>%
      tibble::rownames_to_column("CV") %>%
      pivot_longer(cols = starts_with("trees_"), names_to = "nt", values_to = "oob_error") %>%
      mutate(nt = as.numeric(str_remove(nt, "trees_")),
             cv = factor(str_extract(CV, "[0-9]+$"), levels = names(cv_colors)),
             model = model_name)
    }) )
  
  
  print(w)
  print(unique(tidy_w$CV))
               
  ### ... Summary
  best_w <- tidy_w %>% filter(nt == 300) %>% group_by(model) %>%
    summarise(oob_error = mean(oob_error, na.rm = TRUE),
              oob_sd    = sd(oob_error, na.rm = TRUE),
              .groups = "drop")
  
  best_w <- best_w %>%
    mutate(family_group = case_when(
      model %in% c("dSL", "base", "dSL_A", "base_A") ~ "baseline",
      model == "ALL" ~ "ALL",
      str_detect(model, "^no") ~ "4_families",
      !str_detect(model, "_") ~ "1_family",
      str_count(model, "_") == 1 ~ "2_families",
      str_count(model, "_") == 2 ~ "3_families")) %>%
    mutate(best_flag = oob_error <= min(oob_error) + 0.001)
  
  ### ... Family grouping
  tidy_w <- tidy_w %>%
    mutate(family_group = case_when(
      model %in% c("dSL", "base", "dSL_A", "base_A") ~ "baseline",
      model == "ALL" ~ "ALL",
      str_detect(model, "^no") ~ "4_families",
      !str_detect(model, "_") ~ "1_family",
      str_count(model, "_") == 1 ~ "2_families",
      str_count(model, "_") == 2 ~ "3_families"))
  
  ### ... Plots
  plots_w <- list(
    
    best = ggplot(best_w, aes(x = reorder(model, oob_error), y = oob_error, fill = family_group)) +
      geom_col(aes(alpha = best_flag)) +
      scale_alpha_manual(values = c(0.7, 1), guide = "none") +
      scale_fill_manual(values = family_colors) +
      geom_vline(xintercept = mean(best_w$oob_error), linetype = "dashed") +
      geom_errorbar(aes(ymin = oob_error - oob_sd, ymax = oob_error + oob_sd), width = 0.2) +
      coord_flip() +
      theme_classic() +
      labs(title = paste0(dsm_approach, " OOB error at 300 trees (", w, ")"),
           x = "Model", y = "Mean OOB error"),
    
    base = plot_oob_family(tidy_w, "baseline", 4, cv_colors),
    f1 = plot_oob_family(tidy_w, "1_family",  5, cv_colors),
    f2 = plot_oob_family(tidy_w, "2_families",5, cv_colors),
    f3 = plot_oob_family(tidy_w, "3_families",5, cv_colors),
    f4 = plot_oob_family(tidy_w, "4_families",5, cv_colors),
    all = plot_oob_family(tidy_w, "ALL", 5, cv_colors))
  
  ## 5. Saving data ----
  ### ... Results
  saveRDS(res_w, file.path(weightspath, paste0(dsm_approach, "_OOBerror_", includeSR, cancer_type, ".rds")))
  
  ### ... Summary
  saveRDS(best_w, file.path(weightspath, paste0(dsm_approach, "_summary_OOBe_", includeSR, cancer_type, ".rds")))
  
  ### ... Plots
  saveRDS(plots_w, file.path(weightspath, paste0(dsm_approach, "_plots_OOBe_", includeSR, cancer_type, ".rds")))
}


## 6. Clean environment ----
gc()


