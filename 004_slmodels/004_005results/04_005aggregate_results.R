## 0. Setup, libraries, functions ----
### ... Paths
# path <- here::here()
path <- "/mnt/CCBdata/projects/SynthLeth"
path_scripts <- file.path(path, "000_scripts/004_slmodels/004_004models")

### ... Functions
source(file.path(path_scripts, "04_000functions_04models.R"))
source(file.path(path, "000_scripts/004_slmodels/00_colors.R"))

extract_preds <- function(model_file){
  
  mod <- readRDS(model_file)
  
  rbindlist(lapply(names(mod$preds_test), function(cv){
    pred <- as.data.table(mod$preds_test[[cv]])
    
    pred[, Fold := cv]
    pred
  }),
  fill = TRUE )
}

is_complete_run <- function(run_dir){
  
  meta_ok <- file.exists(file.path(run_dir, "metadata", "config.rds"))
  
  model_ok <- length(list.files(file.path(run_dir, "model"), pattern = "^trained_model.*\\.rds$", full.names = TRUE)) > 0
  
  meta_ok && model_ok
  
}

### ... Variables
# args <- commandArgs(trailingOnly = TRUE)
# params <- parse_args(args, required = c("cancer"))

# cancer_type <- "COAD"
# cancer_type <- params$cancer

cancers   <- c("HNSC","ESCA_AC","ESCA_SCC","STAD","LIHC","CHOL","PAAD","COAD","READ","COADREAD")
approach  <- c("FULL", "CORR", "FEATEX", "EPIVALUE", "EPIGEN", "FSEL")   # or more
models    <- c("FULL", "CORR", "FSEL")   # or FSEL, etc.
weights   <- c("notW","W2","W5","W10")
dsms      <- c("DSM1","DSM2","DSM3")
learners  <- c("EN","RF","XGB")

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
suppressPackageStartupMessages(library(scales))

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


### ... Parallelization
nworkers <- min(5, parallelly::availableCores())
doParallel::registerDoParallel(nworkers)
message("Workers: ", nworkers)

### ... Set values: plots
# learner_table_colors <- c(
#   EN  = "#B79ACF",  # soft purple (from #6C378F)
#   XGB  = "#8FD3C7",  # soft teal (from #0F9D8C)
#   RF = "#9FB2E3"   # soft blue (from #5064C2)
# )
# 
# 
# learner_colors <- c(EN  = "#6C378F", RF  = "#0F9D8C", XGB = "#5064C2")

theme_set(theme_sl())


group_cols <- c("Global models"               = "#009E73",
                "Feature-family models"       = "#2C7FB8",
                "Genomic / Epigenomic models" = "#5E60CE",
                "EPI augmentation models"     = "#CC79A7")




## 1. Loading data ----
# dsmfeatlabels <- readRDS(file.path(inputpath, paste0("DSMallfeats_", includeSR, cancer_type, ".rds")))
mutexcombinations <- readRDS(file.path(path, "004_slmodels", "datafiles", "mutex_combinations.rds")) %>% setDT()



## 2A. Preparing data: FEATURES ----
### ... 2.0. All mutex features ----
mutexcombinations[, ("Var1_omics") := (str_count(Var1_m, "_")+1)]
mutexcombinations[, ("Var2_omics") := (str_count(Var2_m, "_")+1)]
mutexcombinations[, ("Number_omics") := (sprintf("%s-%s",Var1_omics,Var2_omics))]

### ... 2.1. Baseline and family-based ----
feats_dSL <- c("dSL_mutexGain", "dSL_correlexpr", "dSL_deaMut", "dSL_mutexMut", "dSL_mutexLoss", "dSL_pathsdSL")
feats_base <- c("deaMut", "gain_VS_gain", "loss_VS_loss", "snv_VS_snv", "correlexpr", "pathscrgs")
feats_dSL_A  <- c(feats_dSL,  "ATACseqGI", "ATACseqPANCAN")
feats_base_A <- c(feats_base, "ATACseqGI", "ATACseqPANCAN")

feats_DE <- c("deaGain", "deaLoss", "deaLossMet", "deaMet", "deaMut", "deaMutLoss", "deaMutMet", "deaMutMetLoss")
feats_A <- c("ATACseqGI", "ATACseqPANCAN")
feats_M <- mutexcombinations$Comparison
feats_C   <- "correlexpr"
feats_P <- c("pathsKR", "pathsCP", "pathscrgs", "pathsCPcrgs", "pathsKRcrgs",
             "pathsKEGG", "pathsKEGG_MED", "pathsREACTOME", "pathsPID", "pathsBIOCARTA", "pathsWP",
             "pathsKEGGcrgs", "pathsKEGG_MEDcrgs", "pathsREACTOMEcrgs", "pathsPIDcrgs",
             "pathsBIOCARTAcrgs", "pathsWPcrgs")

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


### ... 2.2. Genomic and Epigenomic features ----
### ... A. Epigenomic
DEA_met <- grep("Met", feats_DE, value = TRUE)
MUTEX_met <- grep("met", mutexcombinations$Comparison, value = TRUE)
PATH_crg <- "pathscrgs"
ATAC <- c("ATACseqGI", "ATACseqPANCAN")

### ... B. Genomic
DEA_nomet <- setdiff(feats_DE, DEA_met)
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
# MUTEX_expr_nomet

## 2B. Preparing data: MODELS ----
### ... 2.1. Baseline and family-based ----
featexplore_models <- list(
  ## BASELINES: 4
  M0_dSL  = feats_dSL,
  M0_base = feats_base,
  M0_dSL_A = feats_dSL_A,
  M0_base_A = feats_base_A,
  
  ## 1 FAMILY: 5
  M1_DE = feats_DE,
  M1_P = feats_P,
  M1_A = feats_A,
  # M1_M = feats_M,
  M1_C = feats_C,
  
  # ## 2 FAMILIES: 10
  # M2_DE_P = combine(feats_DE, feats_P),
  # M2_DE_A = combine(feats_DE, feats_A),
  # M2_DE_M = combine(feats_DE, feats_M),
  # M2_DE_C = combine(feats_DE, feats_C),
  # 
  # M2_P_A = combine(feats_P, feats_A),
  # M2_P_M = combine(feats_P, feats_M),
  # M2_P_C = combine(feats_P, feats_C),
  # 
  # M2_A_M = combine(feats_A, feats_M),
  # M2_A_C = combine(feats_A, feats_C),
  # 
  # M2_M_C = combine(feats_M, feats_C),
  # 
  # ## 3 FAMILIES: 10
  # M3_DE_P_A = combine(feats_DE, feats_P, feats_A),
  # M3_DE_P_M = combine(feats_DE, feats_P, feats_M),
  # M3_DE_P_C = combine(feats_DE, feats_P, feats_C),
  # 
  # M3_DE_A_M = combine(feats_DE, feats_A, feats_M),
  # M3_DE_A_C = combine(feats_DE, feats_A, feats_C),
  # M3_DE_M_C = combine(feats_DE, feats_M, feats_C),
  # 
  # M3_P_A_M = combine(feats_P, feats_A, feats_M),
  # M3_P_A_C = combine(feats_P, feats_A, feats_C),
  # M3_P_M_C = combine(feats_P, feats_M, feats_C),
  # 
  # M3_A_M_C = combine(feats_A, feats_M, feats_C),
  
  ## 4 FAMILIES: 5
  M4_noDE = combine(feats_P, feats_A, feats_M, feats_C),
  M4_noP = combine(feats_DE, feats_A, feats_M, feats_C),
  M4_noA = combine(feats_DE, feats_P, feats_M, feats_C),
  M4_noM = combine(feats_DE, feats_P, feats_A, feats_C),
  M4_noC = combine(feats_DE, feats_P, feats_A, feats_M),
  
  ## ALL: 1
  M5_ALL = combine(feats_DE, feats_P, feats_A, feats_M, feats_C),
  
  ## MUTEX: 3+4 = 7
  M6_MUTEX_1vs1 = MUTEX_groups$MUTEX_1vs1,
  M6_MUTEX_4vs4 = MUTEX_groups$MUTEX_4vs4,
  M6_MUTEX_4vs1 = MUTEX_groups$MUTEX_4vs1,
  
  M6_MUTEX_sUU = MUTEX_groups$MUTEX_sUU,
  M6_MUTEX_sOO = MUTEX_groups$MUTEX_sOO,
  M6_MUTEX_sUO = MUTEX_groups$MUTEX_sUO,
  M6_MUTEX_sOU = MUTEX_groups$MUTEX_sOU,
  
  ## ALL (subMUTEX): 4
  M7_ALL_M_1vs1 = combine(feats_DE, feats_P, feats_A, MUTEX_groups$MUTEX_1vs1, feats_C),
  M7_ALL_M_4vs4 = combine(feats_DE, feats_P, feats_A, MUTEX_groups$MUTEX_4vs4, feats_C),
  M7_ALL_M_4vs1 = combine(feats_DE, feats_P, feats_A, MUTEX_groups$MUTEX_4vs1, feats_C),
  
  M7_ALL_M_sUU = combine(feats_DE, feats_P, feats_A, MUTEX_groups$MUTEX_sUU, feats_C),
  M7_ALL_M_sOO = combine(feats_DE, feats_P, feats_A, MUTEX_groups$MUTEX_sOO, feats_C),
  M7_ALL_M_sUO = combine(feats_DE, feats_P, feats_A, MUTEX_groups$MUTEX_sUO, feats_C),
  M7_ALL_M_sOU = combine(feats_DE, feats_P, feats_A, MUTEX_groups$MUTEX_sOU, feats_C))



### ... 2.2. Genomic and Epigenomic ----
epigen_models <- list(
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





### ... 2.3. Epigenomic value ----
epivalue_models <- list(
  ## GEN nomet + 1EPI: 4
  GEN_nomet_DEAmet = combine(DEA_nomet, MUTEX_nomet, DEA_met),
  GEN_nomet_MUTEXmet = combine(DEA_nomet, MUTEX_nomet, MUTEX_met),
  GEN_nomet_CRGS = combine(DEA_nomet, MUTEX_nomet, PATH_crg),
  GEN_nomet_ATAC = combine(DEA_nomet, MUTEX_nomet, ATAC),
  
  ## COEXPR CP + 1EPI: 4
  GEN_coexpr_DEAmet = combine(DEA_nomet, MUTEX_nomet, COEXPR, DEA_met),
  GEN_coexpr_MUTEXmet = combine(DEA_nomet, MUTEX_nomet, COEXPR, MUTEX_met),
  GEN_coexpr_CRGS = combine(DEA_nomet, MUTEX_nomet, COEXPR, PATH_crg),
  GEN_coexpr_ATAC = combine(DEA_nomet, MUTEX_nomet, COEXPR, ATAC),
  
  ## EXPR CP + 1EPI: 4
  GEN_expr_DEAmet = combine(DEA_nomet, MUTEX_no_metexpr, DEA_met),
  GEN_expr_MUTEXmet = combine(DEA_nomet, MUTEX_no_metexpr, MUTEX_met),
  GEN_expr_CRGS = combine(DEA_nomet, MUTEX_no_metexpr, PATH_crg),
  GEN_expr_ATAC = combine(DEA_nomet, MUTEX_no_metexpr, ATAC),
  
  ## CP EXPR + COEXPR + 1EPI: 4
  GEN_expr_coexpr_DEAmet = combine(DEA_nomet, MUTEX_no_metexpr, COEXPR, DEA_met),
  GEN_expr_coexpr_MUTEXmet = combine(DEA_nomet, MUTEX_no_metexpr, COEXPR, MUTEX_met),
  GEN_expr_coexpr_CRGS = combine(DEA_nomet, MUTEX_no_metexpr, COEXPR, PATH_crg),
  GEN_expr_coexpr_ATAC = combine(DEA_nomet, MUTEX_no_metexpr, COEXPR, ATAC),
  
  GEN_met = combine(DEA_nomet, MUTEX_nomet, DEA_met, MUTEX_met),
  GEN_met_CRGS = combine(DEA_nomet, MUTEX_nomet, DEA_met, MUTEX_met, PATH_crg),
  GEN_met_ATAC = combine(DEA_nomet, MUTEX_nomet, DEA_met, MUTEX_met, ATAC),
  GEN_CRGS_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_crg, ATAC),
  GEN_EPI_basic = combine(DEA_nomet, MUTEX_nomet, DEA_met, MUTEX_met, PATH_crg, ATAC),
  
  GEN_metexpr = combine(DEA_nomet, MUTEX_nomet, DEA_met, MUTEX_metexpr),
  GEN_metexpr_CRGS = combine(DEA_nomet, MUTEX_nomet, DEA_met, MUTEX_metexpr, PATH_crg),
  GEN_metexpr_ATAC = combine(DEA_nomet, MUTEX_nomet, DEA_met, MUTEX_metexpr, ATAC),
  GEN_expr_CRGS_ATAC = combine(DEA_nomet, MUTEX_nomet, MUTEX_no_metexpr, PATH_crg, ATAC),
  GEN_EPI_basicexpr = combine(DEA_nomet, MUTEX_nomet, DEA_met, MUTEX_met, MUTEX_metexpr, PATH_crg, ATAC),
  GEN_EPI_global = combine(DEA_nomet, MUTEX_nomet, DEA_met, MUTEX_met, MUTEX_metexpr, PATH_crg, ATAC, COEXPR),
  
  ## BASELINES CP + 1EPI: 4
  GEN_basic_cp_DEAmet = combine(DEA_nomet, MUTEX_nomet, PATH_cp, DEA_met),
  GEN_basic_cp_MUTEXmet = combine(DEA_nomet, MUTEX_nomet, PATH_cp, MUTEX_met),
  GEN_basic_cp_CRGS = combine(DEA_nomet, MUTEX_nomet, PATH_cp, PATH_crg),
  GEN_basic_cp_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_cp, ATAC),
  
  ## BASELINES KR + 1EPI: 4
  GEN_basic_kr_DEAmet = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met),
  GEN_basic_kr_MUTEXmet = combine(DEA_nomet, MUTEX_nomet, PATH_kr, MUTEX_met),
  GEN_basic_kr_CRGS = combine(DEA_nomet, MUTEX_nomet, PATH_kr, PATH_crg),
  GEN_basic_kr_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_kr, ATAC),
  
  ## COEXPR CP + 1EPI: 4
  GEN_coexpr_cp_DEAmet = combine(DEA_nomet, MUTEX_nomet, PATH_cp, COEXPR, DEA_met),
  GEN_coexpr_cp_MUTEXmet = combine(DEA_nomet, MUTEX_nomet, PATH_cp, COEXPR, MUTEX_met),
  GEN_coexpr_cp_CRGS = combine(DEA_nomet, MUTEX_nomet, PATH_cp, COEXPR, PATH_crg),
  GEN_coexpr_cp_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_cp, COEXPR, ATAC),
  
  ## COEXPR KR + 1EPI: 4
  GEN_coexpr_kr_DEAmet = combine(DEA_nomet, MUTEX_nomet, PATH_kr, COEXPR, DEA_met),
  GEN_coexpr_kr_MUTEXmet = combine(DEA_nomet, MUTEX_nomet, PATH_kr, COEXPR, MUTEX_met),
  GEN_coexpr_kr_CRGS = combine(DEA_nomet, MUTEX_nomet, PATH_kr, COEXPR, PATH_crg),
  GEN_coexpr_kr_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_kr, COEXPR, ATAC),
  
  ## EXPR CP + 1EPI: 4
  GEN_expr_cp_DEAmet = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, DEA_met),
  GEN_expr_cp_MUTEXmet = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, MUTEX_met),
  GEN_expr_cp_CRGS = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, PATH_crg),
  GEN_expr_cp_ATAC = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, ATAC),
  
  ## EXPR KR + 1EPI: 4
  GEN_expr_kr_DEAmet = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, DEA_met),
  GEN_expr_kr_MUTEXmet = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, MUTEX_met),
  GEN_expr_kr_CRGS = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, PATH_crg),
  GEN_expr_kr_ATAC = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, ATAC),
  
  ## CP EXPR + COEXPR + 1EPI: 4
  GEN_cp_expr_coexpr_DEAmet = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, COEXPR, DEA_met),
  GEN_cp_expr_coexpr_MUTEXmet = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, COEXPR, MUTEX_met),
  GEN_cp_expr_coexpr_CRGS = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, COEXPR, PATH_crg),
  GEN_cp_expr_coexpr_ATAC = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, COEXPR, ATAC),
  
  ## KR + EXPR + COEXPR + 1EPI: 4
  GEN_kr_expr_coexpr_DEAmet = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, COEXPR, DEA_met),
  GEN_kr_expr_coexpr_MUTEXmet = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, COEXPR, MUTEX_met),
  GEN_kr_expr_coexpr_CRGS = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, COEXPR, PATH_crg),
  GEN_kr_expr_coexpr_ATAC = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, COEXPR, ATAC),
  
  ## + MET: 2
  GEN_met_cp = combine(DEA_nomet, MUTEX_nomet, PATH_cp, DEA_met, MUTEX_met),
  GEN_met_kr = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met, MUTEX_met),
  
  ## + METexpr: 2
  GEN_metexpr_cp = combine(DEA_nomet, MUTEX_nomet, PATH_cp, DEA_met, MUTEX_metexpr),
  GEN_metexpr_kr = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met, MUTEX_metexpr),
  
  ## + MET + CRGs: 2
  GEN_met_cp_CRGS = combine(DEA_nomet, MUTEX_nomet, PATH_cp, DEA_met, MUTEX_met, PATH_crg),
  GEN_met_kr_CRGS = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met, MUTEX_met, PATH_crg),
  
  ## + METEXPR + CRGs: 2
  GEN_metexpr_cp_CRGS = combine(DEA_nomet, MUTEX_nomet, PATH_cp, DEA_met, MUTEX_metexpr, PATH_crg),
  GEN_metexpr_kr_CRGS = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met, MUTEX_metexpr, PATH_crg),
  
  ## + MET + ATAC: 2
  GEN_met_cp_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_cp, DEA_met, MUTEX_met, ATAC),
  GEN_met_kr_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met, MUTEX_met, ATAC),
  
  ## + METEXPR + ATAC: 2
  GEN_metexpr_cp_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_cp, DEA_met, MUTEX_metexpr, ATAC),
  GEN_metexpr_kr_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met, MUTEX_metexpr, ATAC),
  
  ## + CRGs + ATAC: 2
  GEN_cp_CRGS_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_cp, PATH_crg, ATAC),
  GEN_kr_CRGS_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_kr, PATH_crg, ATAC),
  
  ## Basic EPI: 2
  GEN_EPI_basic_cp = combine(DEA_nomet, MUTEX_nomet, PATH_cp,
                             DEA_met, MUTEX_met, PATH_crg, ATAC),
  
  GEN_EPI_basic_kr = combine(DEA_nomet, MUTEX_nomet, PATH_kr, 
                             DEA_met, MUTEX_met, PATH_crg, ATAC),
  
  ## FULL EPI: 2
  GEN_EPI_core_cp = combine(DEA_nomet, MUTEX_nomet, PATH_cp,
                            DEA_met, MUTEX_met, MUTEX_metexpr, PATH_crg, ATAC),
  
  GEN_EPI_core_kr = combine(DEA_nomet, MUTEX_nomet, PATH_kr, 
                            DEA_met, MUTEX_met, MUTEX_metexpr, PATH_crg, ATAC),
  
  ## Global EPI: 2
  GEN_EPI_global_cp = combine(DEA_nomet, MUTEX_nomet, PATH_cp,
                              DEA_met, MUTEX_met, MUTEX_metexpr, PATH_crg, ATAC, COEXPR),
  
  GEN_EPI_global_kr = combine(DEA_nomet, MUTEX_nomet, PATH_kr, 
                              DEA_met, MUTEX_met, MUTEX_metexpr, PATH_crg, ATAC, COEXPR)
  
)


## 3. Loading results ----
# ## one cancer type
# runs <- get_all_runs(path, cancer_type)
# metadata_dt <- rbindlist(lapply(runs, read_metadata), fill = TRUE)

## all cancer types
all_runs <- unlist(lapply(cancers, function(cc) get_all_runs(path, cc)))
metadata_dt <- rbindlist(lapply(all_runs, read_metadata), fill = TRUE)

# Standardize DSM column
if (!"DSM" %in% names(metadata_dt) && "DSM_approach" %in% names(metadata_dt)) {
  setnames(metadata_dt, "DSM_approach", "DSM")
  }

# If both exist (mixed runs), fill missing DSM from DSM_approach
if ("DSM_approach" %in% names(metadata_dt)) {
  metadata_dt[is.na(DSM), DSM := DSM_approach]
  }

if ("DSM_approach" %in% names(metadata_dt)) {
  metadata_dt[, DSM_approach := NULL]
  }


metadata_dt[, timestamp := as.POSIXct(timestamp)]


run_lookup <- data.table(run_id = basename(all_runs), run_path = all_runs)
metadata_dt <- merge(metadata_dt, run_lookup, by = "run_id", all.x = TRUE)

metadata_dt[, complete := vapply(run_path, is_complete_run, logical(1))]

# ## one cancer type
# metadata_latest <- metadata_dt[order(-timestamp), .SD[1], by = .(Cancer, DSM, Approach, FeatureModel, Learner, Weight)]
# metadata_latest[, .N, by = .(DSM, Approach, FeatureModel, Learner, Weight)][N > 1]
# 
# runs_latest <- runs[basename(runs) %in% metadata_latest$run]
# 
# summary_dt <- rbindlist(lapply(runs_latest, read_summary_only), fill = TRUE)
# summary_dt_noweights <- summary_dt %>% filter(Weight == "notW")
# 


## all cancer types
metadata_latest <- metadata_dt[complete == TRUE][order(-timestamp), .SD[1], by = .(Cancer, DSM, Approach, FeatureModel, Learner, Weight)]
# metadata_latest <- metadata_dt[order(-timestamp), .SD[1], by = .(Cancer, DSM, Approach, FeatureModel, Learner, Weight)]

runs_latest <- all_runs[basename(all_runs) %in% metadata_latest$run_id]

summary_dt <- rbindlist(lapply(runs_latest, read_summary_only), fill = TRUE)
summary_dt_noweights <- summary_dt[Weight == "notW"]
summary_dt_noweights[, ApproachLabel := fifelse(Approach == "CORR", "NORED", Approach)]

# 
# model_definitions <- data.table(
#   ShortLabel = c("GEN",
#                  "GEN + Expr",
#                  "GEN + Tx",
#                  "GEN-CP",
#                  "GEN-CP + Expr",
#                  "GEN-KR",
#                  "GEN-KR + Expr",
#                  "MUTEX-GEN + Expr",
#                  "PATH-L + Expr",
#                  "PATH-L + Tx",
#                  "PATH-S + Expr",
#                  "Base + ATAC", 
#                  "EPI + Expr",
#                  "GEN-CP + CRGs",
#                  "GEN-CP + CRGs + Expr",
#                  "GEN-CP + CRGs + Tx",
#                  "GEN-CP + EPI",
#                  "GEN-CP + EPI + Tx",
#                  "GEN-CP + MUTEX-M",
#                  "GEN-CP + MUTEX-M + Tx",
#                  "GEN-CP + Meth + CRGs",
#                  "GEN-KR + CRGs",
#                  "GEN-KR + CRGs + Tx",
#                  "GEN-KR + MUTEX-M + CoEx",
#                  "MUTEX 1v1",
#                  "MUTEX-Ex + MUTEX 1v1",
#                  "NORED"),
#   
#   Omics = c("Genomic: SNV + CNV",
#             "Genomic + Expression",
#             "Genomic + Expression",
#             "Genomic + CP",
#             "Genomic + CP + Expression",
#             "Genomic + KR",
#             "Genomic + KR + Expression",
#             "Genomic + Expression",
#             "Genomic + large pathways + Expression",
#             "Genomic + large pathways + Expression",
#             "Genomic + small pathways + Expression",
#             "SNV + CNV + CRGs + ATAC + Expression",
#             "Epigenomics (methylation + CRGs + ATAC) + Expression",
#             "Genomic + CP + CRGs", 
#             "Genomic + CP + CRGs + Expression", 
#             "Genomic + CP + CRGs + Expression",
#             "Genomic + CP + Epigenomics",
#             "Genomic + CP + Epigenomics + Expression",
#             "Genomic + CP + Methylation",
#             "Genomic + CP + Methylation + Expression",
#             "Genomic + CP + Methylation + CRGs",
#             "Genomic + KR + CRGs", 
#             "Genomic + KR + CRGs + Expression", 
#             "Genomic + KR + CRGs + Methylation + Expression", 
#             "SNV + CNV + Methylation + Expression",
#             "MUTEX-exclusion + MUTEX 1v1 (SNV + CNV + Methylation + Expression + Pathways + CRGs)",
#             "Non-redundant correlation-filtered feature space"),
#   
#   
#   Features = c("DEA No-Methyl + MUTEX No-Methyl",
#                "DEA No-Methyl + MUTEX (No-Methyl + Expr)",
#                "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Coexpr",
#                "DEA No-Methyl + MUTEX No-Methyl + CP",
#                "DEA No-Methyl + MUTEX (No-Methyl + Expr) + CP",
#                "DEA No-Methyl + MUTEX No-Methyl + KR",
#                "DEA No-Methyl + MUTEX (No-Methyl + Expr) + KR",
#                "MUTEX (No-Methyl + Expr)",
#                "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Large PATHS",
#                "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Coexpr + Large PATHS",
#                "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Small PATHS",
#                "DEA-Muts + CRGs + Coexpr + MUTEX-Muts + MUTEX-Loss + MUTEX-Gain + ATAC",
#                "MUTEX (Methyl + Expr) + DEA Methyl + CRGs + ATAC",
#                "(DEA No-Methyl + MUTEX No-Methyl + CP) + CRGs", 
#                "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX (No-Methyl + Expr) + CRGs", 
#                "(DEA No-Methyl + MUTEX No-Methyl + CP) + Expr + Coexpr + CRGs",
#                "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX Methyl + DEA Methyl + CRGs + ATAC",
#                "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX (Methyl + Expr) + DEA Methyl + CRGs + ATAC + Coexpr",
#                "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX Methyl",
#                "(DEA No-Methyl + MUTEX No-Methyl + CP) + Expr + Coexpr + MUTEX Methyl",
#                "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX Methyl + DEA Methyl + CRGs",
#                "(DEA No-Methyl + MUTEX No-Methyl + KR) + CRGs",
#                "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX (No-Methyl + Expr) + Coexpr + CRGs", 
#                "(DEA No-Methyl + MUTEX No-Methyl + KR) + Coexpr + MUTEX Methyl", 
#                "MUTEX subtype: 1-omic vs 1-omic",
#                "All DEA + All pathway + Coexpression + ATAC + CRGs + MUTEX subtype: 1-omic vs 1-omic",
#                "Non-redundant correlation-filtered feature space"))

### ... 3.0. CATALOGS --------------------------------------------------------------------------------------------------
featex_catalog <- data.table(FeatureModel = unique(summary_dt_noweights[Approach == "FEATEX", FeatureModel]))
featex_catalog[, Catalog := "FEATEX"]

featex_catalog[, Feat_Class := fcase(grepl("^M0", FeatureModel), "Baseline",
                                     grepl("^M1", FeatureModel), "Single family",
                                     grepl("^M4", FeatureModel), "Family exclusion",
                                     grepl("^M5", FeatureModel), "FULL",
                                     grepl("^M6", FeatureModel), "MUTEX subfamilies",
                                     grepl("^M7", FeatureModel), "MUTEX exclusion + MUTEX subfamily")]

featex_catalog[, Feat_ClassLabel := fcase(grepl("^M0", FeatureModel), "Base",
                                          grepl("^M1", FeatureModel), "Single",
                                          grepl("^M4", FeatureModel), "Exclusion",
                                          grepl("^M5", FeatureModel), "FULL",
                                          grepl("^M6", FeatureModel), "subMUTEX",
                                          grepl("^M7", FeatureModel), "Integrated")]

featex_catalog[, Feat_FeatureType := fcase(FeatureModel == "M0_base",    "DEA + PATH + MUTEX + COEXPR",
                                           FeatureModel == "M0_dSL",     "DEA + PATH + MUTEX + COEXPR",
                                           FeatureModel == "M0_base_A",  "DEA + PATH + MUTEX + COEXPR + ATAC",
                                           FeatureModel == "M0_dSL_A",   "DEA + PATH + MUTEX + COEXPR + ATAC",
                                           FeatureModel == "M1_DE",      "DEA",
                                           FeatureModel == "M1_P",       "PATH",
                                           FeatureModel == "M1_A",       "ATAC",
                                           FeatureModel == "M1_C",       "COEXPR",
                                           FeatureModel == "M1_M",       "MUTEX",
                                           FeatureModel == "M4_noM",     "DEA + PATH + ATAC + COEXPR",
                                           FeatureModel == "M4_noDE",     "MUTEX + PATH + ATAC + COEXPR",
                                           FeatureModel == "M4_noP",     "DEA + MUTEX + ATAC + COEXPR",
                                           FeatureModel == "M4_noA",     "DEA + PATH + MUTEX + COEXPR",
                                           FeatureModel == "M4_noC",     "DEA + PATH + ATAC + MUTEX",
                                           FeatureModel == "M5_ALL",     "ALL",
                                           grepl("^M6", FeatureModel),   "MUTEX",
                                           grepl("^M7", FeatureModel),   "DEA + PATH + MUTEX + COEXPR + ATAC",
                                           default = FeatureModel)]

featex_catalog[, Feat_FeatureFocus := fcase(FeatureModel == "M0_base",       "Baseline",
                                            FeatureModel == "M0_dSL",        "dSL baseline",
                                            FeatureModel == "M0_base_A",     "Baseline + ATAC",
                                            FeatureModel == "M0_dSL_A",      "dSL baseline + ATAC",
                                            FeatureModel == "M1_DE",         "DEA",
                                            FeatureModel == "M1_P",          "PATH",
                                            FeatureModel == "M1_A",          "ATAC",
                                            FeatureModel == "M1_C",          "COEXPR",
                                            FeatureModel == "M1_M",          "MUTEX",
                                            grepl("^M4", FeatureModel),      "Family exclusion",
                                            # FeatureModel == "M4_noM",        "Family exclusion",
                                            FeatureModel == "M5_ALL",        "FULL",
                                            FeatureModel == "M6_MUTEX_sUU",  "UU",
                                            FeatureModel == "M6_MUTEX_sOO",  "OO",
                                            FeatureModel == "M6_MUTEX_sUO",  "UO",
                                            FeatureModel == "M6_MUTEX_sOU",  "OU",
                                            FeatureModel == "M6_MUTEX_1vs1", "1vs1",
                                            FeatureModel == "M6_MUTEX_4vs4", "4vs4",
                                            FeatureModel == "M6_MUTEX_4vs1", "4vs1",
                                            FeatureModel == "M7_ALL_M_sUU",  "UU",
                                            FeatureModel == "M7_ALL_M_sOO",  "OO",
                                            FeatureModel == "M7_ALL_M_sUO",  "UO",
                                            FeatureModel == "M7_ALL_M_sOU",  "OU",
                                            FeatureModel == "M7_ALL_M_1vs1", "1vs1",
                                            FeatureModel == "M7_ALL_M_4vs4", "4vs4",
                                            FeatureModel == "M7_ALL_M_4vs1", "4vs1",
                                            default = FeatureModel)]

featex_catalog[, Class := fcase(FeatureModel == "M0_base",   "GEN + EPI + Transcriptomics",
                                FeatureModel == "M0_dSL",    "GEN + Transcriptomics + Pathways",
                                FeatureModel == "M0_base_A", "GEN + EPI + Transcriptomics",
                                FeatureModel == "M0_dSL_A",  "GEN + EPI + Transcriptomics + Pathways",
                                FeatureModel == "M1_DE",     "GEN + EPI",
                                FeatureModel == "M1_P",      "Pathways",
                                FeatureModel == "M1_A",      "EPI",
                                FeatureModel == "M1_C",      "Transcriptomics",
                                FeatureModel == "M1_M",      "GEN + EPI + Transcriptomics",
                                FeatureModel == "M4_noM",    "GEN + EPI + Transcriptomics + Pathways",
                                FeatureModel == "M4_noDE",   "GEN + EPI + Transcriptomics + Pathways",
                                FeatureModel == "M4_noP",    "GEN + EPI + Transcriptomics",
                                FeatureModel == "M4_noA",    "GEN + EPI + Transcriptomics + Pathways",
                                FeatureModel == "M4_noC",    "GEN + EPI + Transcriptomics + Pathways",
                                # grepl("^M4", FeatureModel),  "EPI + Transcriptomics + Pathways",
                                grepl("^M5", FeatureModel),  "GEN + EPI + Transcriptomics + Pathways",
                                grepl("^M6", FeatureModel),  "GEN + EPI + Transcriptomics",
                                grepl("^M7", FeatureModel),  "GEN + EPI + Transcriptomics + Pathways")]

featex_catalog[, ClassLabel := fcase(FeatureModel == "M0_base",   "GEN + EPI + Tx",
                                     FeatureModel == "M0_dSL",    "GEN + Tx + PATH",
                                     FeatureModel == "M0_base_A", "GEN + EPI + Tx",
                                     FeatureModel == "M0_dSL_A",  "GEN + EPI + Tx + PATH",
                                     FeatureModel == "M1_DE",     "GEN + EPI",
                                     FeatureModel == "M1_P",      "EPI + PATH",
                                     FeatureModel == "M1_A",      "EPI",
                                     FeatureModel == "M1_C",      "Tx",
                                     FeatureModel == "M1_M",      "GEN + EPI + Tx",
                                     FeatureModel == "M4_noM",    "GEN + EPI + Tx + PATH",
                                     FeatureModel == "M4_noDE",   "GEN + EPI + Tx + PATH",
                                     FeatureModel == "M4_noP",    "GEN + EPI + Tx",
                                     FeatureModel == "M4_noA",    "GEN + EPI + Tx + PATH",
                                     FeatureModel == "M4_noC",    "GEN + EPI + Tx + PATH",
                                     # grepl("^M4", FeatureModel),  "EPI + Tx + PATHS-CRGs",
                                     grepl("^M5", FeatureModel),  "GEN + EPI + Tx + PATH",
                                     grepl("^M6", FeatureModel),  "GEN + EPI + Tx",
                                     grepl("^M7", FeatureModel),  "GEN + EPI + Tx + PATH")]

featex_catalog[, Omics := fcase(
  FeatureModel == "M0_base",    "SNV + CNV + CRGs + Expression",
  FeatureModel == "M0_dSL",     "SNV + CNV + Pathways + Expression",
  FeatureModel == "M0_base_A",  "SNV + CNV + CRGs + Expression + ATAC",
  FeatureModel == "M0_dSL_A",   "SNV + CNV + Pathways + Expression + ATAC",
  FeatureModel == "M1_DE",      "SNV + CNV + Methylation",
  FeatureModel == "M1_P",       "Pathways + CRGs",
  FeatureModel == "M1_A",       "ATAC",
  FeatureModel == "M1_C",       "Expression",
  FeatureModel == "M1_M",       "SNV + CNV + Methylation + Expression",
  FeatureModel == "M4_noM",     "SNV + CNV + Methylation + ATAC + CRGs + Pathways + Expression",
  FeatureModel == "M4_noDE",    "SNV + CNV + Methylation + ATAC + CRGs + Pathways + Expression",
  FeatureModel == "M4_noP",     "SNV + CNV + Methylation + ATAC + Expression",
  FeatureModel == "M4_noA",     "SNV + CNV + Methylation + CRGs + Pathways + Expression",
  FeatureModel == "M4_noC",     "SNV + CNV + Methylation + ATAC + CRGs + Pathways + Expression",
  FeatureModel == "M5_ALL",     "SNV + CNV + Methylation + ATAC + CRGs + Pathways + Expression",
  grepl("^M6", FeatureModel),   "SNV + CNV + Methylation + Expression",
  grepl("^M7", FeatureModel),   "SNV + CNV + Methylation + ATAC + CRGs + Pathways + Expression",
  default = FeatureModel)]


# featex_catalog[, FeatureFocus := fcase(FeatureModel == "M0_base",       "Baseline",
#                                        FeatureModel == "M0_dSL",        "Baseline",
#                                        FeatureModel == "M0_base_A",     "ATAC",
#                                        FeatureModel == "M0_dSL_A",      "ATAC",
#                                        FeatureModel == "M1_DE",         "Methylation",
#                                        FeatureModel == "M1_P",          "PATHS",
#                                        FeatureModel == "M1_A",          "ATAC",
#                                        FeatureModel == "M1_C",          "Coexpression",
#                                        FeatureModel == "M1_M",          "Methylation + Expression",
#                                        FeatureModel == "M4_noM",        "Methylation + Expression + PATHS + CRGs + ATAC + Coexpression",
#                                        FeatureModel == "M4_noDE",        "Methylation + Expression + PATHS + CRGs + ATAC + Coexpression",
#                                        FeatureModel == "M4_noP",        "Methylation + Expression + ATAC + Coexpression",
#                                        FeatureModel == "M4_noA",        "Methylation + Expression + PATHS + CRGs + Coexpression",
#                                        FeatureModel == "M4_noC",        "Methylation + Expression + PATHS + CRGs + ATAC",
#                                        FeatureModel == "M5_ALL",        "Methylation + Expression + PATHS + ATAC + Coexpression",
#                                        grepl("^M6", FeatureModel),      "Methylation + Expression",
#                                        grepl("^M7", FeatureModel),      "ATAC + Coexpression",
#                                        default = FeatureModel)]

featex_catalog[, Features := fcase(
  FeatureModel == "M0_base",       "Baseline: DEA-Muts + MUTEX-Muts + MUTEX-Loss + MUTEX-Gain + CRGs + Coexpr",
  FeatureModel == "M0_dSL",        "dSL baseline:  DEA-Muts + MUTEX-Muts + MUTEX-Loss + MUTEX-Gain + KR + Coexpr",
  FeatureModel == "M0_base_A",     "Baseline + ATAC",
  FeatureModel == "M0_dSL_A",      "dSL baseline + ATAC",
  FeatureModel == "M1_DE",         "DEA (SNV, Loss, Methylation, Gain)",
  FeatureModel == "M1_P",          "PATHS (Large, Small, CP, KR, CRGs)",
  FeatureModel == "M1_A",          "ATAC",
  FeatureModel == "M1_C",          "COEXPR",
  FeatureModel == "M1_M",          "MUTEX (SNV, Gain, Loss, Methylation, Overexpression, Underexpression)",
  FeatureModel == "M4_noM",        "MUTEX exclusion",
  FeatureModel == "M4_noDE",       "DEA exclusion",
  FeatureModel == "M4_noP",        "PATHS exclusion",
  FeatureModel == "M4_noA",        "ATAC exclusion",
  FeatureModel == "M4_noC",        "COEXPR exclusion",
  FeatureModel == "M5_ALL",        "FULL: DEA + MUTEX + PATHS + ATAC + COEXPR",
  FeatureModel == "M6_MUTEX_sUU",  "MUTEX UU",
  FeatureModel == "M6_MUTEX_sOO",  "MUTEX OO",
  FeatureModel == "M6_MUTEX_sUO",  "MUTEX UO",
  FeatureModel == "M6_MUTEX_sOU",  "MUTEX OU",
  FeatureModel == "M6_MUTEX_1vs1", "MUTEX 1vs1",
  FeatureModel == "M6_MUTEX_4vs4", "MUTEX 4vs4",
  FeatureModel == "M6_MUTEX_4vs1", "MUTEX 4vs1",
  FeatureModel == "M7_ALL_M_sUU",  "DEA + PATHS + ATAC + COEXPR + MUTEX UU",
  FeatureModel == "M7_ALL_M_sOO",  "DEA + PATHS + ATAC + COEXPR + MUTEX OO",
  FeatureModel == "M7_ALL_M_sUO",  "DEA + PATHS + ATAC + COEXPR + MUTEX UO",
  FeatureModel == "M7_ALL_M_sOU",  "DEA + PATHS + ATAC + COEXPR + MUTEX OU",
  FeatureModel == "M7_ALL_M_1vs1", "DEA + PATHS + ATAC + COEXPR + MUTEX 1vs1",
  FeatureModel == "M7_ALL_M_4vs4", "DEA + PATHS + ATAC + COEXPR + MUTEX 4vs4",
  FeatureModel == "M7_ALL_M_4vs1", "DEA + PATHS + ATAC + COEXPR + MUTEX 4vs1",
  default = FeatureModel)]

featex_catalog[, Label := fcase(
  FeatureModel == "M0_base",    "Baseline",
  FeatureModel == "M0_dSL",     "dSL Baseline",
  FeatureModel == "M0_base_A",  "Baseline + ATAC",
  FeatureModel == "M0_dSL_A",   "dSL Baseline + ATAC",
  FeatureModel == "M1_DE",      "DEA: GEN + Methyl",
  FeatureModel == "M1_P",       "PATHS: Paths + CRGs",
  FeatureModel == "M1_A",       "ATAC",
  FeatureModel == "M1_C",       "COEXPR: Expr",
  FeatureModel == "M1_M",       "MUTEX: GEN + Methyl + Expr",
  FeatureModel == "M4_noM",     "MUTEX-Ex: GEN + Methyl + Expr + ATAC + CRGs + Paths",
  FeatureModel == "M4_noDE",    "DEA-Ex: GEN + Methyl + Expr + ATAC + CRGs + Paths",
  FeatureModel == "M4_noP",     "PATHS-Ex: GEN + Methyl + Expr + ATAC",
  FeatureModel == "M4_noA",     "ATAC-Ex: GEN + Methyl + Expr + ATAC + CRGs + Paths",
  FeatureModel == "M4_noC",     "COEXPR-Ex: GEN + Methyl + Expr + ATAC + CRGs + Paths",
  FeatureModel == "M5_ALL",     "FULL: GEN + Methyl + Expr + ATAC + CRGs + Paths",
  grepl("^M6", FeatureModel),   "subMUTEX: GEN + Methyl + Expr",
  grepl("^M7", FeatureModel),   "MUTEX-Ex + subMUTEX: GEN + Methyl + Expr + ATAC + CRGs + Paths",
  default = FeatureModel)]

featex_catalog[, ShortLabel := fcase(
  FeatureModel == "M0_base",       "Base",
  FeatureModel == "M0_dSL",        "dSL-Base",
  FeatureModel == "M0_base_A",     "Base + ATAC",
  FeatureModel == "M0_dSL_A",      "dSL-Base + ATAC",
  FeatureModel == "M1_DE",         "DEA",
  FeatureModel == "M1_P",          "PATHS",
  FeatureModel == "M1_A",          "ATAC",
  FeatureModel == "M1_C",          "COEXPR",
  FeatureModel == "M1_M",          "MUTEX",
  FeatureModel == "M4_noM",        "MUTEX-Ex",
  FeatureModel == "M4_noDE",       "DEA-Ex",
  FeatureModel == "M4_noP",        "PATHS-Ex",
  FeatureModel == "M4_noA",        "ATAC-Ex",
  FeatureModel == "M4_noC",        "COEXPR-Ex",
  FeatureModel == "M5_ALL",        "FULL",
  FeatureModel == "M6_MUTEX_sUU",  "MUTEX UU",
  FeatureModel == "M6_MUTEX_sOO",  "MUTEX OO",
  FeatureModel == "M6_MUTEX_sUO",  "MUTEX UO",
  FeatureModel == "M6_MUTEX_sOU",  "MUTEX OU",
  FeatureModel == "M6_MUTEX_1vs1", "MUTEX 1vs1",
  FeatureModel == "M6_MUTEX_4vs4", "MUTEX 4vs4",
  FeatureModel == "M6_MUTEX_4vs1", "MUTEX 4vs1",
  FeatureModel == "M7_ALL_M_sUU",  "MUTEX-Ex + MUTEX UU",
  FeatureModel == "M7_ALL_M_sOO",  "MUTEX-Ex + MUTEX OO",
  FeatureModel == "M7_ALL_M_sUO",  "MUTEX-Ex + MUTEX UO",
  FeatureModel == "M7_ALL_M_sOU",  "MUTEX-Ex + MUTEX OU",
  FeatureModel == "M7_ALL_M_1vs1", "MUTEX-Ex + MUTEX 1vs1",
  FeatureModel == "M7_ALL_M_4vs4", "MUTEX-Ex + MUTEX 4vs4",
  FeatureModel == "M7_ALL_M_4vs1", "MUTEX-Ex + MUTEX 4vs1",
  default = FeatureModel)]

# featex_catalog[, Description := fcase(
#   FeatureModel == "M0_base", "DEA-Muts + CRGs + COEXPR + MUTEX-Muts + MUTEX-Loss + MUTEX-Gain",
#   FeatureModel == "M0_base_A", "DEA-Muts + CRGs + COEXPR + MUTEX-Muts + MUTEX-Loss + MUTEX-Gain + ATAC",
#   FeatureModel == "M1_DE", "DEA family only",
#   FeatureModel == "M1_P", "PATH family only", 
#   FeatureModel == "M1_A", "ATAC family only",
#   FeatureModel == "M1_C", "Coexpression family only",
#   FeatureModel == "M4_noM", "MUTEX exclusion (DEA + PATH + ATAC + COEXPR)",
#   FeatureModel == "M4_noDE", "DEA exclusion (MUTEX + PATH + ATAC + COEXPR)",
#   FeatureModel == "M4_noP", "PATHS exclusion (DEA + MUTEX + ATAC + COEXPR)",
#   FeatureModel == "M4_noA", "ATAC exclusion (DEA + PATH + MUTEX + COEXPR)",
#   FeatureModel == "M4_noC", "COEXPR exclusion (DEA + PATH + ATAC + MUTEX)",
#   grepl("^M6", FeatureModel), "MUTEX subtype only",
#   grepl("^M7", FeatureModel), "MUTEX exclusion model + MUTEX subtype",
#   default = FeatureModel)]

## PATHWAY-FREE COEXPR: 2
epigen_catalog <- data.table(FeatureModel = unique(summary_dt_noweights[Approach == "EPIGEN", FeatureModel]))
epigen_catalog[, Catalog := "EPIGEN"]

epigen_catalog[, Class := fcase(
  # FeatureModel %in% c("GEN_mutex_no_metexpr"), "Transcriptomics",
  
  FeatureModel %in% c("GEN_nomet"), "GEN: SNV + CNV",
  FeatureModel %in% c("GEN_basic_cp", "GEN_basic_kr", "GEN_basic_small", "GEN_basic_large"), "GEN + Pathways",
  FeatureModel %in% c("GEN_no_metexpr", "GEN_coexpr", "GEN_expr_coexpr", "GEN_mutex_no_metexpr"), "GEN + Transcriptomics",
  
  FeatureModel %in% c("GEN_coexpr_cp", "GEN_coexpr_kr", "GEN_expr_cp", "GEN_expr_kr",
                      "GEN_expr_cp_coexpr", "GEN_expr_kr_coexpr",
                      "GEN_coexpr_small", "GEN_coexpr_large", "GEN_expr_small", "GEN_expr_large",
                      "GEN_expr_small_coexpr", "GEN_expr_large_coexpr"), "GEN + Transcriptomics + Pathways",  
  
  FeatureModel %in% c("EPI_basic", "EPI_crgs", "EPI_met"), "EPI",  
  FeatureModel %in% c("EPI_mutex_metexpr", "EPI_metexpr", "EPI_coexpr", "EPI_expr",
                      "EPI_expr_coexpr", "EPI_full"), "EPI + Transcriptomics",
  
  FeatureModel %in% c("GEN_path_small", "GEN_path_large"), "Pathways",
  FeatureModel %in% c("HYB_path_small", "HYB_path_large"), "Pathways-CRGs",
  
  FeatureModel %in% c("HYB_basic_small", "HYB_basic_large"), "GEN + Pathways",
  FeatureModel %in% c("HYB_coexpr_small", "HYB_coexpr_large", "HYB_expr_small", "HYB_expr_large",
                      "HYB_expr_small_coexpr", "HYB_expr_large_coexpr"), "GEN + Transcriptomics + Pathways-CRGs",
  default = "Other")]

epigen_catalog[, ClassLabel := fcase(
  # FeatureModel %in% c("GEN_mutex_no_metexpr"), "Tx",
  
  FeatureModel %in% c("GEN_nomet"), "GEN",
  FeatureModel %in% c("GEN_basic_cp", "GEN_basic_kr", "GEN_basic_small", "GEN_basic_large"), "GEN + PATH",
  FeatureModel %in% c("GEN_no_metexpr", "GEN_coexpr", "GEN_expr_coexpr", "GEN_mutex_no_metexpr"), "GEN + Tx",
  
  FeatureModel %in% c("GEN_coexpr_cp", "GEN_coexpr_kr", "GEN_expr_cp", "GEN_expr_kr",
                      "GEN_expr_cp_coexpr", "GEN_expr_kr_coexpr",
                      "GEN_coexpr_small", "GEN_coexpr_large", "GEN_expr_small", "GEN_expr_large",
                      "GEN_expr_small_coexpr", "GEN_expr_large_coexpr"), "GEN + Tx + PATH",  
  
  FeatureModel %in% c("EPI_basic", "EPI_crgs", "EPI_met"), "EPI",  
  FeatureModel %in% c("EPI_mutex_metexpr", "EPI_metexpr", "EPI_coexpr", "EPI_expr",
                      "EPI_expr_coexpr", "EPI_full"), "EPI + Tx",
  
  FeatureModel %in% c("GEN_path_small", "GEN_path_large"), "PATH",
  FeatureModel %in% c("HYB_path_small", "HYB_path_large"), "PATH-CRGs",
  
  FeatureModel %in% c("HYB_basic_small", "HYB_basic_large"), "GEN + PATH",
  FeatureModel %in% c("HYB_coexpr_small", "HYB_coexpr_large", "HYB_expr_small", "HYB_expr_large",
                      "HYB_expr_small_coexpr", "HYB_expr_large_coexpr"), "GEN + Tx + PATH-CRGs",
  default = "Other")]


epigen_catalog[, Omics := fcase(
  FeatureModel == "GEN_mutex_no_metexpr",  "Genomic + Expression",
  FeatureModel == "GEN_nomet",             "Genomic: SNV + CNV",
  FeatureModel == "GEN_no_metexpr",        "Genomic + Expression",    
  FeatureModel == "GEN_coexpr",            "Genomic + Expression",
  FeatureModel == "GEN_expr_coexpr",       "Genomic + Expression",    
  
  FeatureModel == "EPI_mutex_metexpr",     "Methylation + Expression",
  FeatureModel == "EPI_met",               "Methylation",                                
  FeatureModel == "EPI_metexpr",           "Methylation + Expression",
  FeatureModel == "EPI_crgs",              "CRGs",
  FeatureModel == "EPI_full",              "Methylation + CRGs + ATAC + Expression",
  
  FeatureModel == "GEN_basic_cp",          "Genomic + CP",
  FeatureModel == "GEN_basic_kr",          "Genomic + KR",
  FeatureModel == "EPI_basic",             "Methylation + CRGs + ATAC",
  
  FeatureModel == "GEN_coexpr_cp",         "Genomic + CP + Expression",
  FeatureModel == "GEN_coexpr_kr",         "Genomic + KR + Expression",
  FeatureModel == "EPI_coexpr",            "Methylation + CRGs + ATAC + Expression",
  
  FeatureModel == "GEN_expr_cp",           "Genomic + CP + Expression",
  FeatureModel == "GEN_expr_kr",           "Genomic + KR + Expression",
  FeatureModel == "EPI_expr",              "Methylation + CRGs + ATAC + Expression",
  
  FeatureModel == "GEN_expr_cp_coexpr",    "Genomic + CP + Expression",
  FeatureModel == "GEN_expr_kr_coexpr",    "Genomic + KR + Expression",
  FeatureModel == "EPI_expr_coexpr",       "Methylation + CRGs + ATAC + Expression",
  
  FeatureModel == "GEN_path_small",        "Small pathways",
  FeatureModel == "GEN_path_large",        "Large pathways",
  FeatureModel == "HYB_path_small",        "Small pathways-CRGs",
  FeatureModel == "HYB_path_large",        "Large pathways-CRGs",
  
  FeatureModel == "GEN_basic_small",       "Genomic + Small pathways",
  FeatureModel == "GEN_basic_large",       "Genomic + Large pathways",
  FeatureModel == "HYB_basic_small",       "Genomic + Small pathways-CRGs",
  FeatureModel == "HYB_basic_large",       "Genomic + Large pathways-CRGs",
  
  FeatureModel == "GEN_coexpr_small",      "Genomic + Small pathways + Expression",
  FeatureModel == "GEN_coexpr_large",      "Genomic + Large pathways + Expression",
  FeatureModel == "HYB_coexpr_small",      "Genomic + Small pathways-CRGs + Expression",
  FeatureModel == "HYB_coexpr_large",      "Genomic + Large pathways-CRGs + Expression",                              
  
  FeatureModel == "GEN_expr_small",        "Genomic + Small pathways + Expression",
  FeatureModel == "GEN_expr_large",        "Genomic + Large pathways + Expression",
  FeatureModel == "HYB_expr_small",        "Genomic + Small pathways-CRGs + Expression",
  FeatureModel == "HYB_expr_large",        "Genomic + Large pathways-CRGs + Expression",  
  
  FeatureModel == "GEN_expr_small_coexpr", "Genomic + Small pathways + Expression",  
  FeatureModel == "GEN_expr_large_coexpr", "Genomic + Large pathways + Expression",  
  FeatureModel == "HYB_expr_small_coexpr", "Genomic + Small pathways-CRGs + Expression",  
  FeatureModel == "HYB_expr_large_coexpr", "Genomic + Large pathways-CRGs + Expression",  
  
  default = FeatureModel)]


epigen_catalog[, Features := fcase(
  FeatureModel == "GEN_mutex_no_metexpr",  "Expression: MUTEX (No-Methyl + Expr)",
  FeatureModel == "GEN_nomet",             "DEA No-Methyl + MUTEX No-Methyl",
  FeatureModel == "GEN_no_metexpr",        "DEA No-Methyl + MUTEX (No-Methyl + Expr)",    
  FeatureModel == "GEN_coexpr",            "DEA No-Methyl + MUTEX No-Methyl + Coexpression",
  FeatureModel == "GEN_expr_coexpr",       "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Coexpression",    
  
  FeatureModel == "EPI_mutex_metexpr",     "MUTEX (Methyl + Expr)",
  FeatureModel == "EPI_met",               "Methylation: DEA Methyl + MUTEX Methyl",                                
  FeatureModel == "EPI_metexpr",           "DEA Methyl + MUTEX (Methyl + Expr)",
  FeatureModel == "EPI_crgs",              "CRGs",
  FeatureModel == "EPI_full",              "DEA Methyl + MUTEX (Methyl + Expr) + CRGs + ATAC + Coexpression",
  
  FeatureModel == "GEN_basic_cp",          "DEA No-Methyl + MUTEX No-Methyl + CP",
  FeatureModel == "GEN_basic_kr",          "DEA No-Methyl + MUTEX No-Methyl + KR",
  FeatureModel == "EPI_basic",             "DEA Methyl + MUTEX Methyl + CRGs + ATAC",
  
  FeatureModel == "GEN_coexpr_cp",         "DEA No-Methyl + MUTEX No-Methyl + CP + Coexpression",
  FeatureModel == "GEN_coexpr_kr",         "DEA No-Methyl + MUTEX No-Methyl + KR + Coexpression",
  FeatureModel == "EPI_coexpr",            "DEA Methyl + MUTEX Methyl + CRGs + ATAC + Coexpression",
  
  FeatureModel == "GEN_expr_cp",           "DEA No-Methyl + MUTEX (No-Methyl + Expr) + CP",
  FeatureModel == "GEN_expr_kr",           "DEA No-Methyl + MUTEX (No-Methyl + Expr) + KR",
  FeatureModel == "EPI_expr",              "DEA Methyl + MUTEX (Methyl + Expr) + CRGs + ATAC",
  
  FeatureModel == "GEN_expr_cp_coexpr",    "DEA No-Methyl + MUTEX (No-Methyl + Expr) + CP + Coexpression",
  FeatureModel == "GEN_expr_kr_coexpr",    "DEA No-Methyl + MUTEX (No-Methyl + Expr) + KR + Coexpression",
  FeatureModel == "EPI_expr_coexpr",       "DEA Methyl + MUTEX (Methyl + Expr) + CRGs + ATAC + Coexpression",
  
  FeatureModel == "GEN_path_small",        "Small PATHS",
  FeatureModel == "GEN_path_large",        "Large PATHS",
  FeatureModel == "HYB_path_small",        "Small PATHS-CRGs",
  FeatureModel == "HYB_path_large",        "Large PATHS-CRGs",
  
  FeatureModel == "GEN_basic_small",       "DEA No-Methyl + MUTEX No-Methyl + Small PATHS",
  FeatureModel == "GEN_basic_large",       "DEA No-Methyl + MUTEX No-Methyl + Large PATHS",
  FeatureModel == "HYB_basic_small",       "DEA No-Methyl + MUTEX No-Methyl + Small PATHS-CRGs",
  FeatureModel == "HYB_basic_large",       "DEA No-Methyl + MUTEX No-Methyl + Large PATHS-CRGs",
  
  FeatureModel == "GEN_coexpr_small",      "DEA No-Methyl + MUTEX No-Methyl + Small PATHS + Coexpression",
  FeatureModel == "GEN_coexpr_large",      "DEA No-Methyl + MUTEX No-Methyl + Large PATHS + Coexpression",
  FeatureModel == "HYB_coexpr_small",      "DEA No-Methyl + MUTEX No-Methyl + Small PATHS-CRGs + Coexpression",
  FeatureModel == "HYB_coexpr_large",      "DEA No-Methyl + MUTEX No-Methyl + Large PATHS-CRGs + Coexpression",                              
  
  FeatureModel == "GEN_expr_small",        "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Small PATHS",
  FeatureModel == "GEN_expr_large",        "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Large PATHS",
  FeatureModel == "HYB_expr_small",        "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Small PATHS-CRGs",
  FeatureModel == "HYB_expr_large",        "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Large PATHS-CRGs",  
  
  FeatureModel == "GEN_expr_small_coexpr", "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Small PATHS + Coexpression",  
  FeatureModel == "GEN_expr_large_coexpr", "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Large PATHS + Coexpression",  
  FeatureModel == "HYB_expr_small_coexpr", "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Small PATHS-CRGs + Coexpression",  
  FeatureModel == "HYB_expr_large_coexpr", "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Large PATHS-CRGs + Coexpression",  
  
  default = FeatureModel)]


# 
# epigen_catalog[, FeatureFocus := fcase(
#   FeatureModel == "EPI_met", "Methylation",
#   FeatureModel == "EPI_metexpr", "Methylation + Expression",
#   FeatureModel == "EPI_mutex_metexpr", "Methylation + Expression",
#   FeatureModel == "EPI_crgs", "PATHS",
#   FeatureModel == "EPI_full", "Expression + Coexpression",
#   FeatureModel == "GEN_nomet", "Methylation",
#   FeatureModel == "GEN_mutex_no_metexpr", "Expression",
#   FeatureModel == "GEN_no_metexpr", "Methylation + Expression",
#   
#   grepl("expr.*coexpr.*(small|large)|(small|large).*expr.*coexpr", FeatureModel), "Expression + Coexpression + PATHS",
#   grepl("coexpr.*large|coexpr.*small", FeatureModel), "Coexpression + PATHS",
#   grepl("expr", FeatureModel) & grepl("small|large", FeatureModel) & !grepl("coexpr", FeatureModel), "Expression + PATHS",
#   grepl("expr.*coexpr|coexpr.*expr", FeatureModel), "Expression + Coexpression",
#   
#   grepl("coexpr", FeatureModel), "Coexpression",
#   grepl("expr", FeatureModel), "Expression",
#   grepl("small|large", FeatureModel), "PATHS",
#   
#   grepl("basic", FeatureModel), "Baseline",
#   default = "Integrated")]



epigen_catalog[, Label := fcase(
  FeatureModel == "GEN_mutex_no_metexpr",  "GEN + MUTEX-Expr",
  FeatureModel == "GEN_nomet",             "GEN: SNV + CNV",
  FeatureModel == "GEN_no_metexpr",        "GEN + MUTEX-Expr",    
  FeatureModel == "GEN_coexpr",            "GEN + Coexpr",
  FeatureModel == "GEN_expr_coexpr",       "GEN + MUTEX-Expr + Coexpr",    
  
  FeatureModel == "EPI_mutex_metexpr",     "Methyl-Expr: MUTEX (Methyl + Expr)",
  FeatureModel == "EPI_met",               "Methyl: DEA-Methyl + MUTEX-Methyl",                                
  FeatureModel == "EPI_metexpr",           "Methyl + Expr: DEA-Methyl + MUTEX (Methyl + Expr)",
  FeatureModel == "EPI_crgs",              "CRGs",
  FeatureModel == "EPI_full",              "Methyl + Expr + CRGs + ATAC + Coexpr",
  
  FeatureModel == "GEN_basic_cp",          "GEN + CP",
  FeatureModel == "GEN_basic_kr",          "GEN + KR",
  FeatureModel == "EPI_basic",             "Methyl + CRGs + ATAC",
  
  FeatureModel == "GEN_coexpr_cp",         "GEN + CP + MUTEX-Expr",
  FeatureModel == "GEN_coexpr_kr",         "GEN + KR + MUTEX-Expr",
  FeatureModel == "EPI_coexpr",            "Methyl + Expr + CRGs + ATAC",
  
  FeatureModel == "GEN_expr_cp",           "GEN + CP + MUTEX-Expr",
  FeatureModel == "GEN_expr_kr",           "GEN + KR + MUTEX-Expr",
  FeatureModel == "EPI_expr",              "Methyl + Expr + CRGs + ATAC",
  
  FeatureModel == "GEN_expr_cp_coexpr",    "GEN + CP + MUTEX-Expr",
  FeatureModel == "GEN_expr_kr_coexpr",    "GEN + KR + MUTEX-Expr",
  FeatureModel == "EPI_expr_coexpr",       "Methyl + Expr + CRGs + ATAC",
  
  FeatureModel == "GEN_path_small",        "Small paths",
  FeatureModel == "GEN_path_large",        "Large pathS",
  FeatureModel == "HYB_path_small",        "Small paths-CRGs",
  FeatureModel == "HYB_path_large",        "Large paths-CRGs",
  
  FeatureModel == "GEN_basic_small",       "GEN + Small paths",
  FeatureModel == "GEN_basic_large",       "GEN + Large paths",
  FeatureModel == "HYB_basic_small",       "GEN + Small paths-CRGs",
  FeatureModel == "HYB_basic_large",       "GEN + Large paths-CRGs",
  
  FeatureModel == "GEN_coexpr_small",      "GEN + Small paths + Coexpr",
  FeatureModel == "GEN_coexpr_large",      "GEN + Large paths + Coexpr",
  FeatureModel == "HYB_coexpr_small",      "GEN + Small paths-CRGs + Coexpr",
  FeatureModel == "HYB_coexpr_large",      "GEN + Large paths-CRGs + Coexpr",                              
  
  FeatureModel == "GEN_expr_small",        "GEN + Small paths + MUTEX-Expr",
  FeatureModel == "GEN_expr_large",        "GEN + Large paths + MUTEX-Expr",
  FeatureModel == "HYB_expr_small",        "GEN + Small paths-CRGs + MUTEX-Expr",
  FeatureModel == "HYB_expr_large",        "GEN + Large paths-CRGs + MUTEX-Expr",  
  
  FeatureModel == "GEN_expr_small_coexpr", "GEN + Small paths + MUTEX-Expr + Coexpr",  
  FeatureModel == "GEN_expr_large_coexpr", "GEN + Large paths + MUTEX-Expr + Coexpr",  
  FeatureModel == "HYB_expr_small_coexpr", "GEN + Small paths-CRGs + MUTEX-Expr + Coexpr",  
  FeatureModel == "HYB_expr_large_coexpr", "GEN + Large paths-CRGs + MUTEX-Expr + Coexpr",  
  
  default = FeatureModel)]



epigen_catalog[, ShortLabel := fcase(
  FeatureModel == "GEN_mutex_no_metexpr",  "GEN + MUTEX-Expr",
  FeatureModel == "GEN_nomet",             "GEN",
  FeatureModel == "GEN_no_metexpr",        "GEN + Expr",
  FeatureModel == "GEN_coexpr",            "GEN + Coexpr",
  FeatureModel == "GEN_expr_coexpr",       "GEN + Expr + Coexpr", 
  
  FeatureModel == "EPI_mutex_metexpr",     "Methyl-Expr",
  FeatureModel == "EPI_met",               "Methyl",                                
  FeatureModel == "EPI_metexpr",           "Methyl + Expr",
  FeatureModel == "EPI_crgs",              "CRGs",
  FeatureModel == "EPI_full",              "Methyl + Expr + CRGs + ATAC + Coexpr",
  
  FeatureModel == "GEN_basic_cp",          "GEN + CP",
  FeatureModel == "GEN_basic_kr",          "GEN + KR",
  FeatureModel == "EPI_basic",             "Methyl + CRGs + ATAC",
  
  FeatureModel == "GEN_coexpr_cp",         "GEN + CP + Coexpr",
  FeatureModel == "GEN_coexpr_kr",         "GEN + KR + Coexpr",
  FeatureModel == "EPI_coexpr",            "Methyl + CRGs + ATAC + Coexpr",
  
  FeatureModel == "GEN_expr_cp",           "GEN + Expr + CP",
  FeatureModel == "GEN_expr_kr",           "GEN + Expr + KR",
  FeatureModel == "EPI_expr",              "Methyl + Expr + CRGs + ATAC",
  
  FeatureModel == "GEN_expr_cp_coexpr",    "GEN + Expr + Coexpr + CP",
  FeatureModel == "GEN_expr_kr_coexpr",    "GEN + Expr + Coexpr + KR",
  FeatureModel == "EPI_expr_coexpr",       "Methyl + Expr + CRGs + ATAC + Coexpr",
  
  FeatureModel == "GEN_path_small",        "S-Paths",
  FeatureModel == "GEN_path_large",        "L-Paths",
  FeatureModel == "HYB_path_small",        "S-Paths-CRGs",
  FeatureModel == "HYB_path_large",        "L-Paths-CRGs",
  
  FeatureModel == "GEN_basic_small",       "GEN + S-Paths",
  FeatureModel == "GEN_basic_large",       "GEN + L-Paths",
  FeatureModel == "HYB_basic_small",       "GEN + S-Paths-CRGs",
  FeatureModel == "HYB_basic_large",       "GEN + L-Paths-CRGs",
  
  FeatureModel == "GEN_coexpr_small",      "GEN + S-Paths + Coexpr",
  FeatureModel == "GEN_coexpr_large",      "GEN + L-Paths + Coexpr",
  FeatureModel == "HYB_coexpr_small",      "GEN + S-Paths-CRGs + Coexpr",
  FeatureModel == "HYB_coexpr_large",      "GEN + L-Paths-CRGs + Coexpr",                              
  
  FeatureModel == "GEN_expr_small",        "GEN + S-Paths + Expr",
  FeatureModel == "GEN_expr_large",        "GEN + L-Paths + Expr",
  FeatureModel == "HYB_expr_small",        "GEN + S-Paths-CRGs + Expr",
  FeatureModel == "HYB_expr_large",        "GEN + L-Paths-CRGs + Expr",  
  
  FeatureModel == "GEN_expr_small_coexpr", "GEN + S-Paths + Expr + Coexpr",  
  FeatureModel == "GEN_expr_large_coexpr", "GEN + L-Paths + Tx",  
  FeatureModel == "HYB_expr_small_coexpr", "GEN + S-Paths-CRGs + Expr + Coexpr",  
  FeatureModel == "HYB_expr_large_coexpr", "GEN + L-Paths-CRGs + Expr + Coexpr",  
  
  default = FeatureModel)]



# epigen_catalog[, Description := fcase(
#   FeatureModel == "GEN_mutex_no_metexpr",  "MUTEX (No-Methyl + Expr)",
#   FeatureModel == "GEN_nomet",             "GEN: DEA No-Methyl + MUTEX No-Methyl",
#   FeatureModel == "GEN_no_metexpr",        "DEA No-Methyl + MUTEX (No-Methyl + Expr)",
#   FeatureModel == "GEN_coexpr",            "DEA No-Methyl + MUTEX No-Methyl + Coexpr",
#   FeatureModel == "GEN_expr_coexpr",       "DEA No-Methyl + MUTEX No-Methyl + Expr + Coexpr", 
#   
#   FeatureModel == "EPI_mutex_metexpr",     "MUTEX (Methyl + Expr)",
#   FeatureModel == "EPI_met",               "MUTEX Methyl + DEA Methyl",                                
#   FeatureModel == "EPI_metexpr",           "MUTEX (Methyl + Expr) + DEA Methyl",
#   FeatureModel == "EPI_crgs",              "PATHS CRGs",
#   FeatureModel == "EPI_full",              "MUTEX (Methyl + Expr) + MUTEX Methyl + DEA-Methyl + CRGs + ATAC + Coexpr",
#   
#   FeatureModel == "GEN_basic_cp",          "DEA No-Methyl + MUTEX No-Methyl + CP",
#   FeatureModel == "GEN_basic_kr",          "DEA No-Methyl + MUTEX No-Methyl + KR",
#   FeatureModel == "EPI_basic",             "MUTEX Methyl + DEA Methyl + CRGs + ATAC",
#   
#   FeatureModel == "GEN_coexpr_cp",         "DEA No-Methyl + MUTEX No-Methyl + CP + Coexpr",
#   FeatureModel == "GEN_coexpr_kr",         "DEA No-Methyl + MUTEX No-Methyl + KR + Coexpr",
#   FeatureModel == "EPI_coexpr",            "MUTEX Methyl + DEA Methyl + CRGs + ATAC + Coexpr",
#   
#   FeatureModel == "GEN_expr_cp",           "DEA No-Methyl + MUTEX (No-Methyl + Expr) + CP",
#   FeatureModel == "GEN_expr_kr",           "DEA No-Methyl + MUTEX (No-Methyl + Expr) + KR",
#   FeatureModel == "EPI_expr",              "MUTEX (Methyl + Expr) + DEA Methyl + CRGs + ATAC",
#   
#   FeatureModel == "GEN_expr_cp_coexpr",    "DEA No-Methyl + MUTEX (No-Methyl + Expr) + CP + Coexpr",
#   FeatureModel == "GEN_expr_kr_coexpr",    "DEA No-Methyl + MUTEX (No-Methyl + Expr) + KR + Coexpr",
#   FeatureModel == "EPI_expr_coexpr",       "MUTEX (Methyl + Expr) + DEA Methyl + CRGs + ATAC + Coexpr",
#   
#   FeatureModel == "GEN_path_small",        "Small PATHS: KEGG + PID + BIOCARTA",
#   FeatureModel == "GEN_path_large",        "Large PATHS: WIKIPATHWAYS + KEGG-REACTOME + KEGG MEDICUS + REACTOME + CP",
#   FeatureModel == "HYB_path_small",        "Small PATHS-CRGs: KEGG-CRGs + PID-CRGs + BIOCARTA-CRGs",
#   FeatureModel == "HYB_path_large",        "Large PATHS-CRGs: WIKIPATHWAYS-CRGs + KEGG-REACTOME-CRGs + KEGG MEDICUS-CRGs + REACTOME-CRGs + CP-CRGs",
#   
#   FeatureModel == "GEN_basic_small",       "DEA No-Methyl + MUTEX No-Methyl + Small PATHS",
#   FeatureModel == "GEN_basic_large",       "DEA No-Methyl + MUTEX No-Methyl + Large PATHS",
#   FeatureModel == "HYB_basic_small",       "DEA No-Methyl + MUTEX No-Methyl + Small PATHS-CRGs",
#   FeatureModel == "HYB_basic_large",       "DEA No-Methyl + MUTEX No-Methyl + Large PATHS-CRGs",
#   
#   FeatureModel == "GEN_coexpr_small",      "DEA No-Methyl + MUTEX No-Methyl + Coexpr + Small PATHS",
#   FeatureModel == "GEN_coexpr_large",      "DEA No-Methyl + MUTEX No-Methyl + Coexpr + Large PATHS",
#   FeatureModel == "HYB_coexpr_small",      "DEA No-Methyl + MUTEX No-Methyl + Coexpr + Small PATHS-CRGs",
#   FeatureModel == "HYB_coexpr_large",      "DEA No-Methyl + MUTEX No-Methyl + Coexpr + Large PATHS-CRGs",               
#   
#   FeatureModel == "GEN_expr_small",        "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Small PATHS",
#   FeatureModel == "GEN_expr_large",        "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Large PATHS",
#   FeatureModel == "HYB_expr_small",        "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Small PATHS-CRGs",
#   FeatureModel == "HYB_expr_large",        "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Large PATHS-CRGs",    
#   
#   FeatureModel == "GEN_expr_small_coexpr", "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Coexpr + Small PATHS",
#   FeatureModel == "GEN_expr_large_coexpr", "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Coexpr + Large PATHS",
#   FeatureModel == "HYB_expr_small_coexpr", "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Coexpr + Small PATHS-CRGs",
#   FeatureModel == "HYB_expr_large_coexpr", "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Coexpr + Large PATHS-CRGs",    
#   
#   default = FeatureModel)]





epivalue_catalog <- data.table(FeatureModel = unique(summary_dt_noweights[Approach == "EPIVALUE", FeatureModel]))
epivalue_catalog[, Catalog := "EPIVALUE"]

epivalue_catalog[, Class := fcase(
  grepl("^GEN_nomet_(ATAC|CRGS|DEAmet|MUTEXmet)$", FeatureModel), "Single EPI addition",
  grepl("^GEN_coexpr_(ATAC|CRGS|DEAmet|MUTEXmet)$", FeatureModel), "Single EPI addition + Transcriptomics",
  grepl("^GEN_expr_(ATAC|CRGS|DEAmet|MUTEXmet)$", FeatureModel), "Single EPI addition + Transcriptomics",
  grepl("^GEN_expr_coexpr_(ATAC|CRGS|DEAmet|MUTEXmet)$", FeatureModel), "Single EPI addition + Transcriptomics",
  
  grepl("^GEN_met$", FeatureModel), "Single EPI addition",
  grepl("^GEN_(ATAC|CRGS|met)_(ATAC|CRGS|met)$", FeatureModel), "Two EPI addition",
  grepl("^GEN_EPI_basic$", FeatureModel), "Three EPI addition",

  grepl("^GEN_metexpr$", FeatureModel), "Single EPI addition + Transcriptomics",
  grepl("^GEN_metexpr_(ATAC|CRGS|met)$", FeatureModel), "Two EPI addition + Transcriptomics",
  grepl("^GEN_expr_CRGS_ATAC$", FeatureModel), "Two EPI addition + Transcriptomics",
  grepl("^GEN_EPI_basicexpr$", FeatureModel), "Three EPI addition + Transcriptomics",
  grepl("^GEN_EPI_global$", FeatureModel), "Three EPI addition + Transcriptomics",
  
  
  grepl("^GEN_basic_(cp|kr)_(ATAC|CRGS|DEAmet|MUTEXmet)$", FeatureModel), "Single EPI addition + Paths",
  grepl("^GEN_coexpr_(cp|kr)_(ATAC|CRGS|DEAmet|MUTEXmet)$", FeatureModel), "Single EPI addition + Transcriptomics + Paths",
  grepl("^GEN_expr_(cp|kr)_(ATAC|CRGS|DEAmet|MUTEXmet)$", FeatureModel), "Single EPI addition + Transcriptomics + Paths",
  grepl("^GEN_(cp|kr)_expr_coexpr_(ATAC|CRGS|DEAmet|MUTEXmet)$", FeatureModel), "Single EPI addition + Transcriptomics + Paths",
  
  FeatureModel %in% c("GEN_met_cp", "GEN_met_kr"), "Single EPI addition + Paths",
  FeatureModel %in% c("GEN_metexpr_cp", "GEN_metexpr_kr"), "Single EPI + Transcriptomics + Paths",
  
  FeatureModel %in% c("GEN_cp_CRGS_ATAC", "GEN_kr_CRGS_ATAC", "GEN_met_cp_ATAC", "GEN_met_cp_CRGS", "GEN_met_kr_ATAC",
                      "GEN_met_kr_CRGS"), "Two EPI addition + Paths",
  
  FeatureModel %in% c("GEN_metexpr_cp_ATAC", "GEN_metexpr_cp_CRGS",
                      "GEN_metexpr_kr_ATAC", "GEN_metexpr_kr_CRGS"), "Two EPI + Transcriptomics + Paths",
  
  FeatureModel %in% c("GEN_EPI_basic_cp", "GEN_EPI_basic_kr"), "Three EPI addition + Paths",
  FeatureModel %in% c("GEN_EPI_core_cp", "GEN_EPI_core_kr",
                      "GEN_EPI_global_cp", "GEN_EPI_global_kr"), "Three EPI addition + Transcriptomics + Paths",
  
  default = "Other")]

epivalue_catalog[, ClassLabel := fcase(
  grepl("^GEN_nomet_(ATAC|CRGS|DEAmet|MUTEXmet)$", FeatureModel), "+ 1 EPI",
  grepl("^GEN_coexpr_(ATAC|CRGS|DEAmet|MUTEXmet)$", FeatureModel), "+ 1 EPI + Tx",
  grepl("^GEN_expr_(ATAC|CRGS|DEAmet|MUTEXmet)$", FeatureModel), "+ 1 EPI + Tx",
  grepl("^GEN_expr_coexpr_(ATAC|CRGS|DEAmet|MUTEXmet)$", FeatureModel), "+ 1 EPI + Tx",
  
  grepl("^GEN_met$", FeatureModel), "+ 1 EPI",
  grepl("^GEN_(ATAC|CRGS|met)_(ATAC|CRGS|met)$", FeatureModel), "+ 2 EPI",
  grepl("^GEN_EPI_basic$", FeatureModel), "+ 3 EPI",
  
  grepl("^GEN_metexpr$", FeatureModel), "+ 1 EPI + Tx",
  grepl("^GEN_metexpr_(ATAC|CRGS|met)$", FeatureModel), "+ 2 EPI + Tx",
  grepl("^GEN_expr_CRGS_ATAC$", FeatureModel), "+ 2 EPI + Tx",
  grepl("^GEN_EPI_basicexpr$", FeatureModel), "+ 3 EPI + Tx",
  grepl("^GEN_EPI_global$", FeatureModel), "+ 3 EPI + Tx",
  
  grepl("^GEN_basic_(cp|kr)_(ATAC|CRGS|DEAmet|MUTEXmet)$", FeatureModel), "+ 1 EPI + Paths",
  grepl("^GEN_coexpr_(cp|kr)_(ATAC|CRGS|DEAmet|MUTEXmet)$", FeatureModel), "+ 1 EPI + Tx + Paths",
  grepl("^GEN_expr_(cp|kr)_(ATAC|CRGS|DEAmet|MUTEXmet)$", FeatureModel), "+ 1 EPI + Tx + Paths",
  grepl("^GEN_(cp|kr)_expr_coexpr_(ATAC|CRGS|DEAmet|MUTEXmet)$", FeatureModel), "+ 1 EPI + Tx + Paths",
  
  FeatureModel %in% c("GEN_met_cp", "GEN_met_kr"), "+ 1 EPI + Paths",
  FeatureModel %in% c("GEN_metexpr_cp", "GEN_metexpr_kr"), "+ 1 EPI + Tx + Paths",
  
  FeatureModel %in% c("GEN_cp_CRGS_ATAC", "GEN_kr_CRGS_ATAC", "GEN_met_cp_ATAC", "GEN_met_cp_CRGS", "GEN_met_kr_ATAC",
                      "GEN_met_kr_CRGS"), "+ 2 EPI + Paths",
  
  FeatureModel %in% c("GEN_metexpr_cp_ATAC", "GEN_metexpr_cp_CRGS",
                      "GEN_metexpr_kr_ATAC", "GEN_metexpr_kr_CRGS"), "+ 2 EPI + Tx + Paths",
  
  FeatureModel %in% c("GEN_EPI_basic_cp", "GEN_EPI_basic_kr"), "+ 3 EPI + Paths",
  FeatureModel %in% c("GEN_EPI_core_cp", "GEN_EPI_core_kr",
                      "GEN_EPI_global_cp", "GEN_EPI_global_kr"), "+ 3 EPI + Tx + Paths",
  
  default = "Other")]



epivalue_catalog[, Omics := fcase(
  FeatureModel == "GEN_nomet_DEAmet",            "SNV + CNV + Methylation",   
  FeatureModel == "GEN_nomet_MUTEXmet",          "SNV + CNV + Methylation",    
  FeatureModel == "GEN_nomet_CRGS",              "SNV + CNV + CRGs",        
  FeatureModel == "GEN_nomet_ATAC",              "SNV + CNV + ATAC",
  
  FeatureModel == "GEN_coexpr_DEAmet",           "SNV + CNV + Methylation + Expression",
  FeatureModel == "GEN_coexpr_MUTEXmet",         "SNV + CNV + Methylation + Expression",
  FeatureModel == "GEN_coexpr_CRGS",             "SNV + CNV + CRGs + Expression",      
  FeatureModel == "GEN_coexpr_ATAC",             "SNV + CNV + ATAC + Expression",
  
  FeatureModel == "GEN_expr_DEAmet",             "SNV + CNV + Methylation + Expression",
  FeatureModel == "GEN_expr_MUTEXmet",           "SNV + CNV + Methylation + Expression",
  FeatureModel == "GEN_expr_CRGS",               "SNV + CNV + CRGs + Expression",      
  FeatureModel == "GEN_expr_ATAC",               "SNV + CNV + ATAC + Expression", 
  
  FeatureModel == "GEN_expr_coexpr_DEAmet",      "SNV + CNV + Methylation + Expression",
  FeatureModel == "GEN_expr_coexpr_MUTEXmet",    "SNV + CNV + Methylation + Expression",
  FeatureModel == "GEN_expr_coexpr_CRGS",        "SNV + CNV + CRGs + Expression",  
  FeatureModel == "GEN_expr_coexpr_ATAC",        "SNV + CNV + ATAC + Expression",
  
  FeatureModel == "GEN_met",                     "SNV + CNV + Methylation",
  FeatureModel == "GEN_met_CRGS",                "SNV + CNV + Methylation + CRGs",
  FeatureModel == "GEN_met_ATAC",                "SNV + CNV + Methylation + ATAC",                 
  FeatureModel == "GEN_CRGS_ATAC",               "SNV + CNV + CRGs + ATAC",    
  FeatureModel == "GEN_EPI_basic",               "SNV + CNV + Methylation + CRGs + ATAC",  
  
  FeatureModel == "GEN_metexpr",                 "SNV + CNV + Methylation + Expression",
  FeatureModel == "GEN_metexpr_CRGS",            "SNV + CNV + Methylation + CRGs + Expression",
  FeatureModel == "GEN_metexpr_ATAC",            "SNV + CNV + Methylation + ATAC + Expression",
  FeatureModel == "GEN_expr_CRGS_ATAC",          "SNV + CNV + CRGs + ATAC + Expression",
  FeatureModel == "GEN_EPI_basicexpr",           "SNV + CNV + Methylation + CRGs + ATAC + Expression",   
  FeatureModel == "GEN_EPI_global",              "SNV + CNV + Methylation + CRGs + ATAC + Expression", 
  
  
  
  FeatureModel == "GEN_basic_cp_ATAC",           "SNV + CNV + CP + ATAC",
  FeatureModel == "GEN_basic_cp_CRGS",           "SNV + CNV + CP + CRGs",
  FeatureModel == "GEN_basic_cp_DEAmet",         "SNV + CNV + CP + DEA-Methyl",                 
  FeatureModel == "GEN_basic_cp_MUTEXmet",       "SNV + CNV + CP + MUTEX-Methyl",    
  FeatureModel == "GEN_met_cp",                  "SNV + CNV + CP + Methylation",  
  
  FeatureModel == "GEN_basic_kr_ATAC",           "SNV + CNV + KR + ATAC",
  FeatureModel == "GEN_basic_kr_CRGS",           "SNV + CNV + KR + CRGs",
  FeatureModel == "GEN_basic_kr_DEAmet",         "SNV + CNV + KR + DEA-Methyl",    
  FeatureModel == "GEN_basic_kr_MUTEXmet",       "SNV + CNV + KR + MUTEX-Methyl",    
  FeatureModel == "GEN_met_kr",                  "SNV + CNV + KR + Methylation",
  
  FeatureModel == "GEN_met_cp_ATAC",             "SNV + CNV + CP + Methylation + ATAC",
  FeatureModel == "GEN_met_cp_CRGS",             "SNV + CNV + CP + Methylation + CRGs",
  FeatureModel == "GEN_cp_CRGS_ATAC",            "SNV + CNV + CP + CRGs + ATAC",
  
  FeatureModel == "GEN_met_kr_ATAC",             "SNV + CNV + KR + Methylation + ATAC",
  FeatureModel == "GEN_met_kr_CRGS",             "SNV + CNV + KR + Methylation + CRGs",                      
  FeatureModel == "GEN_kr_CRGS_ATAC",            "SNV + CNV + KR + CRGs + ATAC",   
  
  FeatureModel == "GEN_EPI_basic_cp",            "SNV + CNV + CP + Methylation + CRGs + ATAC",
  FeatureModel == "GEN_EPI_basic_kr",            "SNV + CNV + KR + Methylation + CRGs + ATAC",
  
  FeatureModel == "GEN_expr_cp_ATAC",            "SNV + CNV + CP + ATAC + Expression",  
  FeatureModel == "GEN_expr_cp_CRGS",            "SNV + CNV + CP + CRGs + Expression",  
  FeatureModel == "GEN_expr_cp_DEAmet",          "SNV + CNV + CP + Methylation + Expression",  
  FeatureModel == "GEN_expr_cp_MUTEXmet",        "SNV + CNV + CP + Methylation + Expression",   
  FeatureModel == "GEN_metexpr_cp",              "SNV + CNV + CP + Methylation + Expression",  
  
  FeatureModel == "GEN_expr_kr_ATAC",            "SNV + CNV + KR + ATAC + Expression",                  
  FeatureModel == "GEN_expr_kr_CRGS",            "SNV + CNV + KR + CRGs + Expression",  
  FeatureModel == "GEN_expr_kr_DEAmet",          "SNV + CNV + KR + Methylation + Expression",  
  FeatureModel == "GEN_expr_kr_MUTEXmet",        "SNV + CNV + KR + Methylation + Expression",    
  FeatureModel == "GEN_metexpr_kr",              "SNV + CNV + KR + Methylation + Expression",  
  
  FeatureModel == "GEN_metexpr_cp_ATAC",         "SNV + CNV + CP + Methylation + ATAC + Expression",
  FeatureModel == "GEN_metexpr_cp_CRGS",         "SNV + CNV + CP + Methylation + CRGs + Expression",  
  FeatureModel == "GEN_EPI_core_cp",             "SNV + CNV + CP + Methylation + CRGs + ATAC + Expression",
  
  FeatureModel == "GEN_metexpr_kr_ATAC",         "SNV + CNV + KR + Methylation + ATAC + Expression",
  FeatureModel == "GEN_metexpr_kr_CRGS",         "SNV + CNV + KR + Methylation + CRGs + Expression", 
  FeatureModel == "GEN_EPI_core_kr",             "SNV + CNV + KR + Methylation + CRGs + ATAC + Expression",
  
  FeatureModel == "GEN_coexpr_cp_ATAC",          "SNV + CNV + CP + ATAC + Expression",
  FeatureModel == "GEN_coexpr_cp_CRGS",          "SNV + CNV + CP + CRGs + Expression",
  FeatureModel == "GEN_coexpr_cp_DEAmet",        "SNV + CNV + CP + Methylation + Expression",     
  FeatureModel == "GEN_coexpr_cp_MUTEXmet",      "SNV + CNV + CP + Methylation + Expression",    
  
  FeatureModel == "GEN_coexpr_kr_ATAC",          "SNV + CNV + KR + ATAC + Expression",
  FeatureModel == "GEN_coexpr_kr_CRGS",          "SNV + CNV + KR + CRGs + Expression",
  FeatureModel == "GEN_coexpr_kr_DEAmet",        "SNV + CNV + KR + Methylation + Expression",     
  FeatureModel == "GEN_coexpr_kr_MUTEXmet",      "SNV + CNV + KR + Methylation + Expression",    
  
  FeatureModel == "GEN_cp_expr_coexpr_ATAC",     "SNV + CNV + CP + ATAC + Expression",
  FeatureModel == "GEN_cp_expr_coexpr_CRGS",     "SNV + CNV + CP + CRGs + Expression",
  FeatureModel == "GEN_cp_expr_coexpr_DEAmet",   "SNV + CNV + CP + Methylation + Expression",
  FeatureModel == "GEN_cp_expr_coexpr_MUTEXmet", "SNV + CNV + CP + Methylation + Expression",
  
  FeatureModel == "GEN_kr_expr_coexpr_ATAC",     "SNV + CNV + KR + ATAC + Expression",
  FeatureModel == "GEN_kr_expr_coexpr_CRGS",     "SNV + CNV + KR + CRGs + Expression",
  FeatureModel == "GEN_kr_expr_coexpr_DEAmet",   "SNV + CNV + KR + Methylation + Expression",
  FeatureModel == "GEN_kr_expr_coexpr_MUTEXmet", "SNV + CNV + KR + Methylation + Expression",
  
  FeatureModel == "GEN_EPI_global_cp",           "SNV + CNV + PATHS + Methylation + CRGs + ATAC + Expression",
  FeatureModel == "GEN_EPI_global_kr",           "SNV + CNV + PATHS + Methylation + CRGs + ATAC + Expression",
  
  
  default = FeatureModel)]


epivalue_catalog[, Features := fcase(
  FeatureModel == "GEN_nomet_DEAmet",            "(DEA No-Methyl + MUTEX No-Methyl) + DEA-Methyl",   
  FeatureModel == "GEN_nomet_MUTEXmet",          "(DEA No-Methyl + MUTEX No-Methyl) + MUTEX-Methyl",    
  FeatureModel == "GEN_nomet_CRGS",              "(DEA No-Methyl + MUTEX No-Methyl) + CRGs",        
  FeatureModel == "GEN_nomet_ATAC",              "(DEA No-Methyl + MUTEX No-Methyl) + ATAC",

  FeatureModel == "GEN_coexpr_DEAmet",           "(DEA No-Methyl + MUTEX No-Methyl) + DEA-Methyl + Coexpression",
  FeatureModel == "GEN_coexpr_MUTEXmet",         "(DEA No-Methyl + MUTEX No-Methyl) + MUTEX-Methyl + Coexpression",
  FeatureModel == "GEN_coexpr_CRGS",             "(DEA No-Methyl + MUTEX No-Methyl) + CRGs + Coexpression",      
  FeatureModel == "GEN_coexpr_ATAC",             "(DEA No-Methyl + MUTEX No-Methyl) + ATAC + Coexpression",
  
  FeatureModel == "GEN_expr_DEAmet",             "(DEA No-Methyl + MUTEX No-Methyl) + DEA-Methyl + MUTEX-Expr",   
  FeatureModel == "GEN_expr_MUTEXmet",           "(DEA No-Methyl + MUTEX No-Methyl) + (MUTEX Methyl + Expr)",   
  FeatureModel == "GEN_expr_CRGS",               "(DEA No-Methyl + MUTEX No-Methyl) + CRGs + MUTEX-Expr",    
  FeatureModel == "GEN_expr_ATAC",               "(DEA No-Methyl + MUTEX No-Methyl) + ATAC + MUTEX-Expr", 
  
  FeatureModel == "GEN_expr_coexpr_DEAmet",      "(DEA No-Methyl + MUTEX No-Methyl) + DEA-Methyl + MUTEX-Expr + Coexpression",
  FeatureModel == "GEN_expr_coexpr_MUTEXmet",    "(DEA No-Methyl + MUTEX No-Methyl) + MUTEX (Methyl + Expr) + Coexpression",
  FeatureModel == "GEN_expr_coexpr_CRGS",        "(DEA No-Methyl + MUTEX No-Methyl) + CRGs + MUTEX-Expr + Coexpression",
  FeatureModel == "GEN_expr_coexpr_ATAC",        "(DEA No-Methyl + MUTEX No-Methyl) + ATAC + MUTEX-Expr + Coexpression",
  
  FeatureModel == "GEN_met",                     "(DEA No-Methyl + MUTEX No-Methyl) + (Methylation: DEA-Methyl + MUTEX-Methyl)",
  FeatureModel == "GEN_met_CRGS",                "(DEA No-Methyl + MUTEX No-Methyl) + Methylation + CRGs",
  FeatureModel == "GEN_met_ATAC",                "(DEA No-Methyl + MUTEX No-Methyl) + Methylation + ATAC",                 
  FeatureModel == "GEN_CRGS_ATAC",               "(DEA No-Methyl + MUTEX No-Methyl) + CRGs + ATAC",    
  FeatureModel == "GEN_EPI_basic",               "(DEA No-Methyl + MUTEX No-Methyl) + Methylation + CRGs + ATAC",  
  
  FeatureModel == "GEN_metexpr",                 "(DEA No-Methyl + MUTEX No-Methyl) + DEA-Methyl + MUTEX (Methyl + Expr)",
  FeatureModel == "GEN_metexpr_CRGS",            "(DEA No-Methyl + MUTEX No-Methyl) + CRGs + DEA-Methyl + MUTEX (Methyl + Expr)",
  FeatureModel == "GEN_metexpr_ATAC",            "(DEA No-Methyl + MUTEX No-Methyl) + ATAC + DEA-Methyl + MUTEX (Methyl + Expr)",
  FeatureModel == "GEN_expr_CRGS_ATAC",          "(DEA No-Methyl + MUTEX No-Methyl) + CRGs + ATAC + MUTEX-Expr",
  FeatureModel == "GEN_EPI_basicexpr",           "(DEA No-Methyl + MUTEX No-Methyl) + CRGs + ATAC + DEA-Methyl + MUTEX (Methyl + Expr)",   
  FeatureModel == "GEN_EPI_global",              "(DEA No-Methyl + MUTEX No-Methyl) + CRGs + ATAC + DEA-Methyl + MUTEX (Methyl + Expr) + Coexpression", 
  
  
  
  FeatureModel == "GEN_basic_cp_ATAC",           "(DEA No-Methyl + MUTEX No-Methyl) + CP + ATAC",
  FeatureModel == "GEN_basic_cp_CRGS",           "(DEA No-Methyl + MUTEX No-Methyl) + CP + CRGs",
  FeatureModel == "GEN_basic_cp_DEAmet",         "(DEA No-Methyl + MUTEX No-Methyl) + CP + DEA-Methyl",                 
  FeatureModel == "GEN_basic_cp_MUTEXmet",       "(DEA No-Methyl + MUTEX No-Methyl) + CP + MUTEX-Methyl",    
  FeatureModel == "GEN_met_cp",                  "(DEA No-Methyl + MUTEX No-Methyl) + CP + Methylation",  
  
  FeatureModel == "GEN_basic_kr_ATAC",           "(DEA No-Methyl + MUTEX No-Methyl) + KR + ATAC",
  FeatureModel == "GEN_basic_kr_CRGS",           "(DEA No-Methyl + MUTEX No-Methyl) + KR + CRGs",
  FeatureModel == "GEN_basic_kr_DEAmet",         "(DEA No-Methyl + MUTEX No-Methyl) + KR + DEA-Methyl",    
  FeatureModel == "GEN_basic_kr_MUTEXmet",       "(DEA No-Methyl + MUTEX No-Methyl) + KR + MUTEX-Methyl",    
  FeatureModel == "GEN_met_kr",                  "(DEA No-Methyl + MUTEX No-Methyl) + KR + Methylation",
  
  FeatureModel == "GEN_met_cp_ATAC",             "(DEA No-Methyl + MUTEX No-Methyl) + CP + Methylation + ATAC",
  FeatureModel == "GEN_met_cp_CRGS",             "(DEA No-Methyl + MUTEX No-Methyl) + CP + Methylation + CRGs",
  FeatureModel == "GEN_cp_CRGS_ATAC",            "(DEA No-Methyl + MUTEX No-Methyl) + CP + CRGs + ATAC",
  
  FeatureModel == "GEN_met_kr_ATAC",             "(DEA No-Methyl + MUTEX No-Methyl) + KR + Methylation + ATAC",
  FeatureModel == "GEN_met_kr_CRGS",             "(DEA No-Methyl + MUTEX No-Methyl) + KR + Methylation + CRGs",                      
  FeatureModel == "GEN_kr_CRGS_ATAC",            "(DEA No-Methyl + MUTEX No-Methyl) + KR + CRGs + ATAC",   
  
  FeatureModel == "GEN_EPI_basic_cp",            "(DEA No-Methyl + MUTEX No-Methyl) + CP + Methylation + CRGs + ATAC",
  FeatureModel == "GEN_EPI_basic_kr",            "(DEA No-Methyl + MUTEX No-Methyl) + KR + Methylation + CRGs + ATAC",
  
  FeatureModel == "GEN_expr_cp_ATAC",            "(DEA No-Methyl + MUTEX No-Methyl) + CP + ATAC + MUTEX-Expr",  
  FeatureModel == "GEN_expr_cp_CRGS",            "(DEA No-Methyl + MUTEX No-Methyl) + CP + CRGs + MUTEX-Expr",  
  FeatureModel == "GEN_expr_cp_DEAmet",          "(DEA No-Methyl + MUTEX No-Methyl) + CP + DEA-Methyl + MUTEX-Expr",  
  FeatureModel == "GEN_expr_cp_MUTEXmet",        "(DEA No-Methyl + MUTEX No-Methyl) + CP + MUTEX (Methyl + Expr)",   
  FeatureModel == "GEN_metexpr_cp",              "(DEA No-Methyl + MUTEX No-Methyl) + CP + DEA-Methyl + MUTEX (Methyl + Expr)",  
  
  FeatureModel == "GEN_expr_kr_ATAC",            "(DEA No-Methyl + MUTEX No-Methyl) + KR + ATAC + Expression",                  
  FeatureModel == "GEN_expr_kr_CRGS",            "(DEA No-Methyl + MUTEX No-Methyl) + KR + CRGs + Expression",  
  FeatureModel == "GEN_expr_kr_DEAmet",          "(DEA No-Methyl + MUTEX No-Methyl) + KR + DEA-Methyl + Expression",  
  FeatureModel == "GEN_expr_kr_MUTEXmet",        "(DEA No-Methyl + MUTEX No-Methyl) + KR + MUTEX-Methy + Expression",    
  FeatureModel == "GEN_metexpr_kr",              "(DEA No-Methyl + MUTEX No-Methyl) + KR + DEA-Methyl + MUTEX (Methyl + Expr)",  
  
  FeatureModel == "GEN_metexpr_cp_ATAC",         "(DEA No-Methyl + MUTEX No-Methyl) + CP + DEA-Methyl + MUTEX (Methyl + Expr) + ATAC",
  FeatureModel == "GEN_metexpr_cp_CRGS",         "(DEA No-Methyl + MUTEX No-Methyl) + CP + DEA-Methyl + MUTEX (Methyl + Expr) + CRGs",  
  FeatureModel == "GEN_EPI_core_cp",             "(DEA No-Methyl + MUTEX No-Methyl) + CP + DEA-Methyl + MUTEX (Methyl + Expr) + CRGs + ATAC",
  
  FeatureModel == "GEN_metexpr_kr_ATAC",         "(DEA No-Methyl + MUTEX No-Methyl) + KR + DEA-Methyl + MUTEX (Methyl + Expr) + ATAC",
  FeatureModel == "GEN_metexpr_kr_CRGS",         "(DEA No-Methyl + MUTEX No-Methyl) + KR + DEA-Methyl + MUTEX (Methyl + Expr) + CRGs", 
  FeatureModel == "GEN_EPI_core_kr",             "(DEA No-Methyl + MUTEX No-Methyl) + KR + DEA-Methyl + MUTEX (Methyl + Expr) + CRGs + ATAC",
  
  FeatureModel == "GEN_coexpr_cp_ATAC",          "(DEA No-Methyl + MUTEX No-Methyl) + CP + ATAC + Coexpression",
  FeatureModel == "GEN_coexpr_cp_CRGS",          "(DEA No-Methyl + MUTEX No-Methyl) + CP + CRGs + Coexpression",
  FeatureModel == "GEN_coexpr_cp_DEAmet",        "(DEA No-Methyl + MUTEX No-Methyl) + CP + DEA-Methyl + Coexpression",     
  FeatureModel == "GEN_coexpr_cp_MUTEXmet",      "(DEA No-Methyl + MUTEX No-Methyl) + CP + MUTEX-Methyl + Coexpression",    
  
  FeatureModel == "GEN_coexpr_kr_ATAC",          "(DEA No-Methyl + MUTEX No-Methyl) + KR + ATAC + Coexpression",
  FeatureModel == "GEN_coexpr_kr_CRGS",          "(DEA No-Methyl + MUTEX No-Methyl) + KR + CRGs + Coexpression",
  FeatureModel == "GEN_coexpr_kr_DEAmet",        "(DEA No-Methyl + MUTEX No-Methyl) + KR + DEA-Methyl + Coexpression",     
  FeatureModel == "GEN_coexpr_kr_MUTEXmet",      "(DEA No-Methyl + MUTEX No-Methyl) + KR + MUTEX-Methyl + Coexpression",    
  
  FeatureModel == "GEN_cp_expr_coexpr_ATAC",     "(DEA No-Methyl + MUTEX No-Methyl) + CP + ATAC + MUTEX-Expr + Coexpression",
  FeatureModel == "GEN_cp_expr_coexpr_CRGS",     "(DEA No-Methyl + MUTEX No-Methyl) + CP + CRGs + MUTEX-Expr + Coexpression",
  FeatureModel == "GEN_cp_expr_coexpr_DEAmet",   "(DEA No-Methyl + MUTEX No-Methyl) + CP + DEA-Methyl + MUTEX-Expr + Coexpression",
  FeatureModel == "GEN_cp_expr_coexpr_MUTEXmet", "(DEA No-Methyl + MUTEX No-Methyl) + CP + MUTEX (Methyl + Expr) + Coexpression",
  
  FeatureModel == "GEN_kr_expr_coexpr_ATAC",     "(DEA No-Methyl + MUTEX No-Methyl) + KR + ATAC + MUTEX-Expr + Coexpression",
  FeatureModel == "GEN_kr_expr_coexpr_CRGS",     "(DEA No-Methyl + MUTEX No-Methyl) + KR + CRGs + MUTEX-Expr + Coexpression",
  FeatureModel == "GEN_kr_expr_coexpr_DEAmet",   "(DEA No-Methyl + MUTEX No-Methyl) + KR + DEA-Methyl + MUTEX-Expr + Coexpression",
  FeatureModel == "GEN_kr_expr_coexpr_MUTEXmet", "(DEA No-Methyl + MUTEX No-Methyl) + KR + MUTEX (Methyl + Expr) + Coexpression",
  
  FeatureModel == "GEN_EPI_global_cp",           "(DEA No-Methyl + MUTEX No-Methyl) + CP + DEA-Methyl + MUTEX (Methyl + Expr) + CRGs + ATAC + Coexpression",
  FeatureModel == "GEN_EPI_global_kr",           "(DEA No-Methyl + MUTEX No-Methyl) + KR + DEA-Methyl + MUTEX (Methyl + Expr) + CRGs + ATAC + Coexpression",
  
  
  default = FeatureModel)]


epivalue_catalog[, Label := fcase(
  FeatureModel == "GEN_nomet_DEAmet",            "GEN + DEA-Methyl",   
  FeatureModel == "GEN_nomet_MUTEXmet",          "GEN + MUTEX-Methyl",    
  FeatureModel == "GEN_nomet_CRGS",              "GEN + CRGs",        
  FeatureModel == "GEN_nomet_ATAC",              "GEN + ATAC",
  
  FeatureModel == "GEN_coexpr_DEAmet",           "GEN + DEA-Methyl + Coexpr",
  FeatureModel == "GEN_coexpr_MUTEXmet",         "GEN + MUTEX-Methyl + Coexpr",
  FeatureModel == "GEN_coexpr_CRGS",             "GEN + CRGs + Coexpr",      
  FeatureModel == "GEN_coexpr_ATAC",             "GEN + ATAC + Coexpr",
  
  FeatureModel == "GEN_expr_DEAmet",             "GEN + DEA-Methyl + MUTEX-Expr",   
  FeatureModel == "GEN_expr_MUTEXmet",           "GEN + MUTEX (Methyl + Expr)",   
  FeatureModel == "GEN_expr_CRGS",               "GEN + CRGs + MUTEX-Expr",    
  FeatureModel == "GEN_expr_ATAC",               "GEN + ATAC + MUTEX-Expr", 
  
  FeatureModel == "GEN_expr_coexpr_DEAmet",      "GEN + DEA-Methyl + MUTEX-Expr + Coexpr",
  FeatureModel == "GEN_expr_coexpr_MUTEXmet",    "GEN + MUTEX (Methyl + Expr) + Coexpr",
  FeatureModel == "GEN_expr_coexpr_CRGS",        "GEN + CRGs + MUTEX-Expr + Coexpr",
  FeatureModel == "GEN_expr_coexpr_ATAC",        "GEN + ATAC + MUTEX-Expr + Coexpr",
  
  FeatureModel == "GEN_met",                     "GEN + Methyl",
  FeatureModel == "GEN_met_CRGS",                "GEN + Methyl + CRGs",
  FeatureModel == "GEN_met_ATAC",                "GEN + Methyl + ATAC",                 
  FeatureModel == "GEN_CRGS_ATAC",               "GEN + CRGs + ATAC",    
  FeatureModel == "GEN_EPI_basic",               "GEN + Methyl + CRGs + ATAC",  
  
  FeatureModel == "GEN_metexpr",                 "GEN + Methyl + Expr",
  FeatureModel == "GEN_metexpr_CRGS",            "GEN + Methyl + CRGs + Expr",
  FeatureModel == "GEN_metexpr_ATAC",            "GEN + Methyl + ATAC + Expr",                 
  FeatureModel == "GEN_expr_CRGS_ATAC",          "GEN + CRGs + ATAC + Expr",        
  FeatureModel == "GEN_EPI_basicexpr",           "GEN + Methyl + CRGs + ATAC + Expr",   
  FeatureModel == "GEN_EPI_global",              "GEN + Methyl + CRGs + ATAC + Expr + Coexpr", 
  
  
  
  FeatureModel == "GEN_basic_cp_ATAC",           "GEN-CP + ATAC",
  FeatureModel == "GEN_basic_cp_CRGS",           "GEN-CP + CRGs",
  FeatureModel == "GEN_basic_cp_DEAmet",         "GEN-CP + DEA-Methyl",                 
  FeatureModel == "GEN_basic_cp_MUTEXmet",       "GEN-CP + MUTEX-Methyl",    
  FeatureModel == "GEN_met_cp",                  "GEN-CP + Methyl",  
  
  FeatureModel == "GEN_basic_kr_ATAC",           "GEN-KR + ATAC",
  FeatureModel == "GEN_basic_kr_CRGS",           "GEN-KR + CRGs",
  FeatureModel == "GEN_basic_kr_DEAmet",         "GEN-KR + DEA-Methyl",    
  FeatureModel == "GEN_basic_kr_MUTEXmet",       "GEN-KR + MUTEX-Methyl",    
  FeatureModel == "GEN_met_kr",                  "GEN-KR + Methyl",
  
  FeatureModel == "GEN_met_cp_ATAC",             "GEN-CP + Methyl + ATAC",
  FeatureModel == "GEN_met_cp_CRGS",             "GEN-CP + Methyl + CRGs",
  FeatureModel == "GEN_cp_CRGS_ATAC",            "GEN-CP + CRGs + ATAC",
  
  FeatureModel == "GEN_met_kr_ATAC",             "GEN-KR + Methyl + ATAC",
  FeatureModel == "GEN_met_kr_CRGS",             "GEN-KR + Methyl + CRGs",                      
  FeatureModel == "GEN_kr_CRGS_ATAC",            "GEN-KR + CRGs + ATAC",   
  
  FeatureModel == "GEN_EPI_basic_cp",            "GEN-CP + Methyl + CRGs + ATAC",
  FeatureModel == "GEN_EPI_basic_kr",            "GEN-KR + Methyl + CRGs + ATAC",
  
  FeatureModel == "GEN_expr_cp_ATAC",            "GEN-CP + ATAC + Expr",  
  FeatureModel == "GEN_expr_cp_CRGS",            "GEN-CP + CRGs + Expr",  
  FeatureModel == "GEN_expr_cp_DEAmet",          "GEN-CP + DEA-Methyl + Expr",  
  FeatureModel == "GEN_expr_cp_MUTEXmet",        "GEN-CP + MUTEX-Methyl + Expr",   
  FeatureModel == "GEN_metexpr_cp",              "GEN-CP + Methyl + Expr",  
  
  FeatureModel == "GEN_expr_kr_ATAC",            "GEN-KR + ATAC + Expr",                  
  FeatureModel == "GEN_expr_kr_CRGS",            "GEN-KR + CRGs + Expr",  
  FeatureModel == "GEN_expr_kr_DEAmet",          "GEN-KR + DEA-Methyl + Expr",  
  FeatureModel == "GEN_expr_kr_MUTEXmet",        "GEN-KR + MUTEX-Methy + Expr",    
  FeatureModel == "GEN_metexpr_kr",              "GEN-KR + Methyl + Expr",  
  
  FeatureModel == "GEN_metexpr_cp_ATAC",         "GEN-CP + Methyl + ATAC + Expr",
  FeatureModel == "GEN_metexpr_cp_CRGS",         "GEN-CP + Methyl + CRGs + Expr",  
  FeatureModel == "GEN_EPI_core_cp",             "GEN-CP + Methyl + CRGs + ATAC + Expr",
  
  FeatureModel == "GEN_metexpr_kr_ATAC",         "GEN-KR + Methyl + ATAC + Expr",
  FeatureModel == "GEN_metexpr_kr_CRGS",         "GEN-KR + Methyl + CRGs + Expr", 
  FeatureModel == "GEN_EPI_core_kr",             "GEN-KR + Methyl + CRGs + ATAC + Expr",
  
  FeatureModel == "GEN_coexpr_cp_ATAC",          "GEN-CP + ATAC + Coexpr",
  FeatureModel == "GEN_coexpr_cp_CRGS",          "GEN-CP + CRGs + Coexpr",
  FeatureModel == "GEN_coexpr_cp_DEAmet",        "GEN-CP + DEA-Methyl + Coexpr",     
  FeatureModel == "GEN_coexpr_cp_MUTEXmet",      "GEN-CP + MUTEX-Methyl + Coexpr",    
  
  FeatureModel == "GEN_coexpr_kr_ATAC",          "GEN-KR + ATAC + Coexpr",
  FeatureModel == "GEN_coexpr_kr_CRGS",          "GEN-KR + CRGs + Coexpr",
  FeatureModel == "GEN_coexpr_kr_DEAmet",        "GEN-KR + DEA Methyl + Coexpr",     
  FeatureModel == "GEN_coexpr_kr_MUTEXmet",      "GEN-KR + MUTEX Methyl + Coexpr",    
  
  FeatureModel == "GEN_cp_expr_coexpr_ATAC",     "GEN-CP + ATAC + Expr + Coexpr",
  FeatureModel == "GEN_cp_expr_coexpr_CRGS",     "GEN-CP + CRGs + Expr + Coexpr",
  FeatureModel == "GEN_cp_expr_coexpr_DEAmet",   "GEN-CP + DEA-Methyl + Expr + Coexpr",
  FeatureModel == "GEN_cp_expr_coexpr_MUTEXmet", "GEN-CP + MUTEX-Methyl + Expr + Coexpr",
  
  FeatureModel == "GEN_kr_expr_coexpr_ATAC",     "GEN-KR + ATAC + Expr + Coexpr",
  FeatureModel == "GEN_kr_expr_coexpr_CRGS",     "GEN-KR + CRGs + Expr + Coexpr",
  FeatureModel == "GEN_kr_expr_coexpr_DEAmet",   "GEN-KR + DEA-Methyl + Expr + Coexpr",
  FeatureModel == "GEN_kr_expr_coexpr_MUTEXmet", "GEN-KR + MUTEX-Methyl + Expr + Coexpr",
  
  FeatureModel == "GEN_EPI_global_cp",           "GEN-CP + Methyl + CRGs + ATAC + Expr + Coexpr",
  FeatureModel == "GEN_EPI_global_kr",           "GEN-KR + Methyl + CRGs + ATAC + Expr + Coexpr",
  
  
  default = FeatureModel)]



epivalue_catalog[, ShortLabel := fcase(
  FeatureModel == "GEN_nomet_DEAmet",            "GEN + DEA-Methyl",   
  FeatureModel == "GEN_nomet_MUTEXmet",          "GEN + MUTEX-Methyl",    
  FeatureModel == "GEN_nomet_CRGS",              "GEN + CRGs",        
  FeatureModel == "GEN_nomet_ATAC",              "GEN + ATAC",
  
  FeatureModel == "GEN_coexpr_DEAmet",           "GEN + DEA-Methyl + Coexpr",
  FeatureModel == "GEN_coexpr_MUTEXmet",         "GEN + MUTEX-Methyl + Coexpr",
  FeatureModel == "GEN_coexpr_CRGS",             "GEN + CRGs + Coexpr",      
  FeatureModel == "GEN_coexpr_ATAC",             "GEN + ATAC + Coexpr",
  
  FeatureModel == "GEN_expr_DEAmet",             "GEN + DEA-Methyl + Expr",   
  FeatureModel == "GEN_expr_MUTEXmet",           "GEN + MUTEX-Methyl + Expr",   
  FeatureModel == "GEN_expr_CRGS",               "GEN + CRGs + Expr",    
  FeatureModel == "GEN_expr_ATAC",               "GEN + ATAC + Expr", 
  
  FeatureModel == "GEN_expr_coexpr_DEAmet",      "GEN + DEA-Methyl + Expr + Coexpr",
  FeatureModel == "GEN_expr_coexpr_MUTEXmet",    "GEN + MUTEX-Methyl + Expr + Coexpr",
  FeatureModel == "GEN_expr_coexpr_CRGS",        "GEN + CRGs + Tx",
  FeatureModel == "GEN_expr_coexpr_ATAC",        "GEN + ATAC + Tx",
  
  FeatureModel == "GEN_met",                     "GEN + Methyl",
  FeatureModel == "GEN_met_CRGS",                "GEN + Methyl + CRGs",
  FeatureModel == "GEN_met_ATAC",                "GEN + Methyl + ATAC",                 
  FeatureModel == "GEN_CRGS_ATAC",               "GEN + CRGs + ATAC",    
  FeatureModel == "GEN_EPI_basic",               "GEN + Methyl + CRGs + ATAC",  
  
  FeatureModel == "GEN_metexpr",                 "GEN + Methyl + Expr",
  FeatureModel == "GEN_metexpr_CRGS",            "GEN + Methyl + CRGs + Expr",
  FeatureModel == "GEN_metexpr_ATAC",            "GEN + Methyl + ATAC + Expr",                 
  FeatureModel == "GEN_expr_CRGS_ATAC",          "GEN + CRGs + ATAC + Expr",        
  FeatureModel == "GEN_EPI_basicexpr",           "GEN + Methyl + CRGs + ATAC + Expr",   
  FeatureModel == "GEN_EPI_global",              "GEN + Methyl + CRGs + ATAC + Expr + Coexpr", 
  
  
  
  FeatureModel == "GEN_basic_cp_ATAC",           "GEN-CP + ATAC",
  FeatureModel == "GEN_basic_cp_CRGS",           "GEN-CP + CRGs",
  FeatureModel == "GEN_basic_cp_DEAmet",         "GEN-CP + DEA-Methyl",                 
  FeatureModel == "GEN_basic_cp_MUTEXmet",       "GEN-CP + MUTEX-Methyl",    
  FeatureModel == "GEN_met_cp",                  "GEN-CP + Methyl",  
  
  FeatureModel == "GEN_basic_kr_ATAC",           "GEN-KR + ATAC",
  FeatureModel == "GEN_basic_kr_CRGS",           "GEN-KR + CRGs",
  FeatureModel == "GEN_basic_kr_DEAmet",         "GEN-KR + DEA-Methyl",    
  FeatureModel == "GEN_basic_kr_MUTEXmet",       "GEN-KR + MUTEX-Methyl",    
  FeatureModel == "GEN_met_kr",                  "GEN-KR + Methyl",
  
  FeatureModel == "GEN_met_cp_ATAC",             "GEN-CP + Methyl + ATAC",
  FeatureModel == "GEN_met_cp_CRGS",             "GEN-CP + Methyl + CRGs",
  FeatureModel == "GEN_cp_CRGS_ATAC",            "GEN-CP + CRGs + ATAC",
  
  FeatureModel == "GEN_met_kr_ATAC",             "GEN-KR + Methyl + ATAC",
  FeatureModel == "GEN_met_kr_CRGS",             "GEN-KR + Methyl + CRGs",                      
  FeatureModel == "GEN_kr_CRGS_ATAC",            "GEN-KR + CRGs + ATAC",   
  
  FeatureModel == "GEN_EPI_basic_cp",            "GEN-CP + Methyl + CRGs + ATAC",
  FeatureModel == "GEN_EPI_basic_kr",            "GEN-KR + Methyl + CRGs + ATAC",
  
  FeatureModel == "GEN_expr_cp_ATAC",            "GEN-CP + ATAC + Expr",  
  FeatureModel == "GEN_expr_cp_CRGS",            "GEN-CP + CRGs + Expr",  
  FeatureModel == "GEN_expr_cp_DEAmet",          "GEN-CP + DEA-Methyl + Expr",  
  FeatureModel == "GEN_expr_cp_MUTEXmet",        "GEN-CP + MUTEX-Methyl + Expr",   
  FeatureModel == "GEN_metexpr_cp",              "GEN-CP + Methyl + Expr",  
  
  FeatureModel == "GEN_expr_kr_ATAC",            "GEN-KR + ATAC + Expr",                  
  FeatureModel == "GEN_expr_kr_CRGS",            "GEN-KR + CRGs + Expr",  
  FeatureModel == "GEN_expr_kr_DEAmet",          "GEN-KR + DEA-Methyl + Expr",  
  FeatureModel == "GEN_expr_kr_MUTEXmet",        "GEN-KR + MUTEX-Methy + Expr",    
  FeatureModel == "GEN_metexpr_kr",              "GEN-KR + Methyl + Expr",  
  
  FeatureModel == "GEN_metexpr_cp_ATAC",         "GEN-CP + Methyl + ATAC + Expr",
  FeatureModel == "GEN_metexpr_cp_CRGS",         "GEN-CP + Methyl + CRGs + Expr",  
  FeatureModel == "GEN_EPI_core_cp",             "GEN-CP + Methyl + CRGs + ATAC + Expr",
  
  FeatureModel == "GEN_metexpr_kr_ATAC",         "GEN-KR + Methyl + ATAC + Expr",
  FeatureModel == "GEN_metexpr_kr_CRGS",         "GEN-KR + Methyl + CRGs + Expr", 
  FeatureModel == "GEN_EPI_core_kr",             "GEN-KR + Methyl + CRGs + ATAC + Expr",
  
  FeatureModel == "GEN_coexpr_cp_ATAC",          "GEN-CP + ATAC + Coexpr",
  FeatureModel == "GEN_coexpr_cp_CRGS",          "GEN-CP + CRGs + Coexpr",
  FeatureModel == "GEN_coexpr_cp_DEAmet",        "GEN-CP + DEA-Methyl + Coexpr",     
  FeatureModel == "GEN_coexpr_cp_MUTEXmet",      "GEN-CP + MUTEX-Methyl + Coexpr",    
  
  FeatureModel == "GEN_coexpr_kr_ATAC",          "GEN-KR + ATAC + Coexpr",
  FeatureModel == "GEN_coexpr_kr_CRGS",          "GEN-KR + CRGs + Coexpr",
  FeatureModel == "GEN_coexpr_kr_DEAmet",        "GEN-KR + DEA Methyl + Coexpr",     
  FeatureModel == "GEN_coexpr_kr_MUTEXmet",      "GEN + KR + M-Methyl + Coexpr",    
  
  FeatureModel == "GEN_cp_expr_coexpr_ATAC",     "GEN-CP + ATAC + Expr + Coexpr",
  FeatureModel == "GEN_cp_expr_coexpr_CRGS",     "GEN-CP + CRGs + Expr + Coexpr",
  FeatureModel == "GEN_cp_expr_coexpr_DEAmet",   "GEN-CP + DEA-Methyl + Expr + Coexpr",
  FeatureModel == "GEN_cp_expr_coexpr_MUTEXmet", "GEN-CP + MUTEX-Methyl + Expr + Coexpr",
  
  FeatureModel == "GEN_kr_expr_coexpr_ATAC",     "GEN-KR + ATAC + Expr + Coexpr",
  FeatureModel == "GEN_kr_expr_coexpr_CRGS",     "GEN-KR + CRGs + Expr + Coexpr",
  FeatureModel == "GEN_kr_expr_coexpr_DEAmet",   "GEN-KR + DEA-Methyl + Expr + Coexpr",
  FeatureModel == "GEN_kr_expr_coexpr_MUTEXmet", "GEN-KR + MUTEX-Methyl + Expr + Coexpr",
  
  FeatureModel == "GEN_EPI_global_cp",           "GEN + EPI + CP + Tx",
  FeatureModel == "GEN_EPI_global_kr",           "GEN + EPI + KR + Tx",
  
  
  default = FeatureModel)]


epivalue_catalog[, Description := fcase(
  FeatureModel == "GEN_nomet_DEAmet",            "(DEA No-Methyl + MUTEX No-Methyl) + DEA-Methyl",   
  FeatureModel == "GEN_nomet_MUTEXmet",          "(DEA No-Methyl + MUTEX No-Methyl) + MUTEX-Methyl",    
  FeatureModel == "GEN_nomet_CRGS",              "(DEA No-Methyl + MUTEX No-Methyl) + CRGs",        
  FeatureModel == "GEN_nomet_ATAC",              "(DEA No-Methyl + MUTEX No-Methyl) + ATAC",
  
  FeatureModel == "GEN_coexpr_DEAmet",           "(DEA No-Methyl + MUTEX No-Methyl) + DEA-Methyl + Coexpr",
  FeatureModel == "GEN_coexpr_MUTEXmet",         "(DEA No-Methyl + MUTEX No-Methyl) + MUTEX-Methyl + Coexpr",
  FeatureModel == "GEN_coexpr_CRGS",             "(DEA No-Methyl + MUTEX No-Methyl) + CRGs + Coexpr",      
  FeatureModel == "GEN_coexpr_ATAC",             "(DEA No-Methyl + MUTEX No-Methyl) + ATAC + Coexpr",
  
  FeatureModel == "GEN_expr_DEAmet",             "(DEA No-Methyl + MUTEX No-Methyl) + DEA-Methyl + Expr",   
  FeatureModel == "GEN_expr_MUTEXmet",           "(DEA No-Methyl + MUTEX No-Methyl) + MUTEX-Methyl + Expr",   
  FeatureModel == "GEN_expr_CRGS",               "(DEA No-Methyl + MUTEX No-Methyl) + CRGs + Expr",    
  FeatureModel == "GEN_expr_ATAC",               "(DEA No-Methyl + MUTEX No-Methyl) + ATAC + Expr", 
  
  FeatureModel == "GEN_expr_coexpr_DEAmet",      "(DEA No-Methyl + MUTEX No-Methyl) + DEA-Methyl + Expr + Coexpr",
  FeatureModel == "GEN_expr_coexpr_MUTEXmet",    "(DEA No-Methyl + MUTEX No-Methyl) + MUTEX-Methyl + Expr + Coexpr",
  FeatureModel == "GEN_expr_coexpr_CRGS",        "(DEA No-Methyl + MUTEX No-Methyl) + CRGs + Expr + Coexpr",
  FeatureModel == "GEN_expr_coexpr_ATAC",        "(DEA No-Methyl + MUTEX No-Methyl) + ATAC + Expr + Coexpr",
  
  FeatureModel == "GEN_met",                     "(DEA No-Methyl + MUTEX No-Methyl) + Methyl",
  FeatureModel == "GEN_met_CRGS",                "(DEA No-Methyl + MUTEX No-Methyl) + Methyl + CRGs",
  FeatureModel == "GEN_met_ATAC",                "(DEA No-Methyl + MUTEX No-Methyl) + Methyl + ATAC",                 
  FeatureModel == "GEN_CRGS_ATAC",               "(DEA No-Methyl + MUTEX No-Methyl) + CRGs + ATAC",    
  FeatureModel == "GEN_EPI_basic",               "(DEA No-Methyl + MUTEX No-Methyl) + Methyl + CRGs + ATAC",  
  
  FeatureModel == "GEN_metexpr",                 "(DEA No-Methyl + MUTEX No-Methyl) + Methyl + Expr",
  FeatureModel == "GEN_metexpr_CRGS",            "(DEA No-Methyl + MUTEX No-Methyl) + Methyl + CRGs + Expr",
  FeatureModel == "GEN_metexpr_ATAC",            "(DEA No-Methyl + MUTEX No-Methyl) + Methyl + ATAC + Expr",        
  FeatureModel == "GEN_expr_CRGS_ATAC",          "(DEA No-Methyl + MUTEX No-Methyl) + CRGs + ATAC + Expr",   
  FeatureModel == "GEN_EPI_basicexpr",           "(DEA No-Methyl + MUTEX No-Methyl) + Methyl + CRGs + ATAC + Expr",   
  FeatureModel == "GEN_EPI_global",              "(DEA No-Methyl + MUTEX No-Methyl) + Methyl + CRGs + ATAC + Expr + Coexpr", 
  
  
  FeatureModel == "GEN_basic_cp_ATAC",           "(DEA No-Methyl + MUTEX No-Methyl + CP) + ATAC",
  FeatureModel == "GEN_basic_cp_CRGS",           "(DEA No-Methyl + MUTEX No-Methyl + CP) + CRGs",
  FeatureModel == "GEN_basic_cp_DEAmet",         "(DEA No-Methyl + MUTEX No-Methyl + CP) + DEA Methyl",                 
  FeatureModel == "GEN_basic_cp_MUTEXmet",       "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX Methyl",    
  FeatureModel == "GEN_met_cp",                  "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX Methyl + DEA Methyl",
  
  FeatureModel == "GEN_basic_kr_ATAC",           "(DEA No-Methyl + MUTEX No-Methyl + KR) + ATAC",
  FeatureModel == "GEN_basic_kr_CRGS",           "(DEA No-Methyl + MUTEX No-Methyl + KR) + CRGs",
  FeatureModel == "GEN_basic_kr_DEAmet",         "(DEA No-Methyl + MUTEX No-Methyl + KR) + DEA Methyl",    
  FeatureModel == "GEN_basic_kr_MUTEXmet",       "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX Methyl",    
  FeatureModel == "GEN_met_kr",                  "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX Methyl + DEA Methyl",
  
  FeatureModel == "GEN_met_cp_ATAC",             "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX Methyl + DEA Methyl + ATAC",
  FeatureModel == "GEN_met_cp_CRGS",             "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX Methyl + DEA Methyl + CRGs",
  FeatureModel == "GEN_cp_CRGS_ATAC",            "(DEA No-Methyl + MUTEX No-Methyl + CP) + CRGs + ATAC",
  
  FeatureModel == "GEN_met_kr_ATAC",             "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX Methyl + DEA Methyl + ATAC",
  FeatureModel == "GEN_met_kr_CRGS",             "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX Methyl + DEA Methyl + CRGs",                      
  FeatureModel == "GEN_kr_CRGS_ATAC",            "(DEA No-Methyl + MUTEX No-Methyl + KR) + CRGs + ATAC",
  
  FeatureModel == "GEN_metexpr_cp",              "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX (Methyl + Expr) + DEA Methyl",  
  FeatureModel == "GEN_metexpr_cp_ATAC",         "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX (Methyl + Expr) + DEA Methyl + ATAC",
  FeatureModel == "GEN_metexpr_cp_CRGS",         "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX (Methyl + Expr) + DEA Methyl + CRGs",  
  
  FeatureModel == "GEN_metexpr_kr",              "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX (Methyl + Expr) + DEA Methyl",  
  FeatureModel == "GEN_metexpr_kr_ATAC",         "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX (Methyl + Expr) + DEA Methyl + ATAC",
  FeatureModel == "GEN_metexpr_kr_CRGS",         "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX (Methyl + Expr) + DEA Methyl + CRGs",  
  
  FeatureModel == "GEN_EPI_basic_cp",            "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX Methyl + DEA Methyl + CRGs + ATAC",
  FeatureModel == "GEN_EPI_basic_kr",            "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX Methyl + DEA Methyl + CRGs + ATAC",
  FeatureModel == "GEN_EPI_core_cp",             "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX (Methyl + Expr) + DEA Methyl + CRGs + ATAC",
  FeatureModel == "GEN_EPI_core_kr",             "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX (Methyl + Expr) + DEA Methyl + CRGs + ATAC",
  FeatureModel == "GEN_EPI_global_cp",           "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX (Methyl + Expr) + DEA Methyl + CRGs + ATAC + Coexpr",
  FeatureModel == "GEN_EPI_global_kr",           "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX (Methyl + Expr) + DEA Methyl + CRGs + ATAC + Coexpr",
  
  FeatureModel == "GEN_coexpr_cp_ATAC",          "(DEA No-Methyl + MUTEX No-Methyl + CP) + Coexpr + ATAC",
  FeatureModel == "GEN_coexpr_cp_CRGS",          "(DEA No-Methyl + MUTEX No-Methyl + CP) + Coexpr + CRGs",
  FeatureModel == "GEN_coexpr_cp_DEAmet",        "(DEA No-Methyl + MUTEX No-Methyl + CP) + Coexpr + DEA Methyl",     
  FeatureModel == "GEN_coexpr_cp_MUTEXmet",      "(DEA No-Methyl + MUTEX No-Methyl + CP) + Coexpr + MUTEX Methyl",    
  
  FeatureModel == "GEN_coexpr_kr_ATAC",          "(DEA No-Methyl + MUTEX No-Methyl + KR) + Coexpr + ATAC",
  FeatureModel == "GEN_coexpr_kr_CRGS",          "(DEA No-Methyl + MUTEX No-Methyl + KR) + Coexpr + CRGs",
  FeatureModel == "GEN_coexpr_kr_DEAmet",        "(DEA No-Methyl + MUTEX No-Methyl + KR) + Coexpr + DEA Methyl",     
  FeatureModel == "GEN_coexpr_kr_MUTEXmet",      "(DEA No-Methyl + MUTEX No-Methyl + KR) + Coexpr + MUTEX Methyl",    
  
  FeatureModel == "GEN_cp_expr_coexpr_ATAC",     "(DEA No-Methyl + MUTEX No-Methyl + CP) + Expr + Coexpr + ATAC",
  FeatureModel == "GEN_cp_expr_coexpr_CRGS",     "(DEA No-Methyl + MUTEX No-Methyl + CP) + Expr + Coexpr + CRGs",
  FeatureModel == "GEN_cp_expr_coexpr_DEAmet",   "(DEA No-Methyl + MUTEX No-Methyl + CP) + Expr + Coexpr + DEA Methyl",
  FeatureModel == "GEN_cp_expr_coexpr_MUTEXmet", "(DEA No-Methyl + MUTEX No-Methyl + CP) + Expr + Coexpr + MUTEX Methyl",
  
  FeatureModel == "GEN_kr_expr_coexpr_ATAC",     "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX (No-Methyl + Expr) + Coexpr + ATAC",
  FeatureModel == "GEN_kr_expr_coexpr_CRGS",     "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX (No-Methyl + Expr) + Coexpr + CRGs",
  FeatureModel == "GEN_kr_expr_coexpr_DEAmet",   "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX (No-Methyl + Expr) + Coexpr + DEA Methyl",
  FeatureModel == "GEN_kr_expr_coexpr_MUTEXmet", "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX (No-Methyl + Expr) + Coexpr + MUTEX Methyl",
  
  FeatureModel == "GEN_expr_cp_ATAC",            "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX (No-Methyl + Expr) + ATAC",  
  FeatureModel == "GEN_expr_cp_CRGS",            "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX (No-Methyl + Expr) + CRGs",  
  FeatureModel == "GEN_expr_cp_DEAmet",          "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX (No-Methyl + Expr) + DEA Methyl",  
  FeatureModel == "GEN_expr_cp_MUTEXmet",        "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX (No-Methyl + Expr) + MUTEX Methyl",  
  
  FeatureModel == "GEN_expr_kr_ATAC",            "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX (No-Methyl + Expr) + ATAC",                  
  FeatureModel == "GEN_expr_kr_CRGS",            "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX (No-Methyl + Expr) + CRGs",  
  FeatureModel == "GEN_expr_kr_DEAmet",          "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX (No-Methyl + Expr) + DEA Methyl",  
  FeatureModel == "GEN_expr_kr_MUTEXmet",        "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX (No-Methyl + Expr) + MUTEX Methyl",  
  
  default = FeatureModel)]


# overview_catalog <- copy(featex_catalog[!FeatureModel %in% c("M0_dSL", "M0_dSL_A")])
# 
# overview_catalog <- rbindlist(list(
#   data.table(FeatureModel = c("FULL", "CORR"), Catalog = "GLOBAL",
#              Class = "Global models", ClassLabel = "Global models",
#              FeatureType = "DEA + PATH + MUTEX + COEXPR + ATAC",
#              FeatureFocus = "DEA + PATH + MUTEX + COEXPR + ATAC",
#              Label = c("FULL", "CORR"),
#              Description = c("Complete feature space", "Correlation-filtered feature space"),
#              Order = c(-2L, -1L), OrderFam = c(-2L, -1L)),
#   overview_catalog),
#   fill = TRUE)

global_catalog <-   data.table(FeatureModel = c("FULL", "CORR"), Catalog = "GLOBAL",
                               Class = "Global models", ClassLabel = "Global models",
                               Omics = "Methylation + Expression + PATHS + PATHS-CRGs + CRGs + ATAC + Coexpression",
                               Features = "Methylation + Expression + PATHS + PATHS-CRGs + CRGs + ATAC + Coexpression",
                               Label = c("FULL", "NORED"),
                               ShortLabel = c("FULL", "NORED"),
                               Description = c("Complete feature space", "Correlation-filtered feature space"),
                               Order = c(-2L, -1L), OrderFam = c(-2L, -1L))

# featex_master <- copy(featex_catalog)[, Catalog := "FEATEX"]
# epigen_master <- copy(epigen_catalog)[, Catalog := "EPIGEN"]
# epivalue_master <- copy(epivalue_catalog)[, Catalog := "EPIVALUE"]

common_cols <- Reduce(intersect,
                      list(names(global_catalog), names(featex_catalog), names(epigen_catalog), names(epivalue_catalog)))

model_catalog <- rbindlist(lapply(list(global_catalog, featex_catalog, epigen_catalog, epivalue_catalog),
                                  function(x) x[, ..common_cols]),
                           use.names = TRUE)
# 
# short_labels <- c(
#   "MUTEX exclusion + 1vs1" = "MUTEX-Ex + MUTEX 1v1",
#   "MUTEX No-Methyl + Expr" = "MUTEX-GEN + Expr",
#   "1vs1" = "MUTEX 1v1",
#   "Baseline + ATAC" = "Base + ATAC",
#   "CORR" = "NORED",
#   "Expr" = "MUTEX Expr",
#   
#   "No-Methyl" = "GEN",
#   "No-Methyl + CP" = "GEN-CP",
#   "No-Methyl + KR" = "GEN-KR",
#   
#   "No-Methyl + Expr" = "GEN + Expr",
#   "No-Methyl + Expr + CP" = "GEN-CP + Expr",
#   "No-Methyl + Expr + KR" = "GEN-KR + Expr",
#   
#   "No-Methyl + Expr + Coexpr" = "GEN + Tx",
#   "No-Methyl + Expr + Coexpr + KR" = "GEN-KR + Tx",
#   "No-Methyl + Large PATHS + Expr" = "PATH-L + Expr",
#   "No-Methyl + Large PATHS + Expr + Coexpr" = "PATH-L + Tx",
#   "No-Methyl + Small PATHS + Expr" = "PATH-S + Expr",
#   
#   "GEN-CP + CRGs" = "GEN-CP + CRGs",
#   "GEN-KR + CRGs" = "GEN-KR + CRGs",
#   "GEN-CP + CRGs + Expr" = "GEN-CP + CRGs + Expr",
#   "GEN-KR + CRGs + Expr + Coexpr" = "GEN-KR + CRGs + Tx",
#   "GEN-CP + CRGs + Expr + Coexpr" = "GEN-CP + CRGs + Tx",
#   "GEN-CP + MUTEX-Methyl" = "GEN-CP + MUTEX-M",
#   "GEN-CP + MUTEX-Methyl + Expr + Coexpr" = "GEN-CP + MUTEX-M + Tx",
#   "GEN-KR + MUTEX Methyl + Coexpr" = "GEN-KR + MUTEX-M + CoEx",
#   "GEN-CP + Methyl + CRGs" = "GEN-CP + Meth + CRGs",
#   "GEN-CP + Methyl + CRGs + ATAC" = "GEN-CP + EPI",
#   "GEN-CP + Methyl + CRGs + ATAC + Expr + Coexpr" = "GEN-CP + EPI + Tx",
#   "Methyl + CRGs + ATAC + Coexpr" = "EPI + CoEx",
#   "Methyl + Expr + CRGs + ATAC" = "EPI + Expr"
# )
# 
# model_catalog[, ShortLabel := fcoalesce(short_labels[Label], Label)]



### Models categories 
# epi_models <- c(model_catalog$FeatureModel[grepl("^EPI_", model_catalog$FeatureModel)], "M1_A")
# genepitx_models <- unique(model_catalog[grepl("Transcriptomics|Global models", Class), FeatureModel])

excluded_models <- c("M0_dSL", "M0_dSL_A")

gen_models <- c("GEN_basic_cp", "GEN_basic_kr", "GEN_nomet", "GEN_path_small", "GEN_path_large",
                "GEN_basic_small", "GEN_basic_large")

gentx_models <- c("GEN_coexpr", "GEN_expr_coexpr", "GEN_coexpr_cp", "GEN_coexpr_kr", "GEN_expr_cp", "GEN_expr_kr",
                  "GEN_expr_cp_coexpr", "GEN_expr_kr_coexpr", "GEN_no_metexpr",
                  "GEN_coexpr_small", "GEN_coexpr_large", "GEN_expr_small", "GEN_expr_large",
                  "GEN_expr_small_coexpr", "GEN_expr_large_coexpr", "GEN_mutex_no_metexpr")

epi_models <- c("EPI_basic", "EPI_crgs", "EPI_met", "M1_A")
epitx_models <- c("EPI_coexpr", "EPI_expr_coexpr", "EPI_expr", "EPI_metexpr", "EPI_mutex_metexpr", "EPI_full")

tx_models <- model_catalog[Class == "Transcriptomics", FeatureModel]

all_models <- c(gen_models, gentx_models, epi_models, epitx_models)

genepitx_models <- setdiff(unique(model_catalog[grepl("Transcriptomics|Global models", Class), FeatureModel]),
                           all_models)

genepi_models <- setdiff(unique(model_catalog$FeatureModel), c(excluded_models, all_models, genepitx_models))



model_catalog[, OmicsGroup := fifelse(FeatureModel %in% c(gen_models, gentx_models), "GEN",
                                      fifelse(FeatureModel %in% c(tx_models), "Tx", "EPI"))]

model_catalog[, FeatureSpace := fifelse(FeatureModel %in% c(gen_models, gentx_models, tx_models), "GEN",
                                        fifelse(FeatureModel %in% c(epi_models, epitx_models), "EPI",
                                                "GEN+EPI"))]

model_catalog[, FeatureSpaceTx := 
                fifelse(FeatureModel %in% c(gen_models), "GEN",
                        fifelse(FeatureModel %in% c(gentx_models), "GEN+Tx",
                                fifelse(FeatureModel %in% c(epi_models), "EPI",
                                        fifelse(FeatureModel %in% c(epitx_models), "EPI+Tx",
                                                fifelse(FeatureModel %in% c(tx_models), "Tx",
                                                        fifelse(FeatureModel %in% c(genepi_models), "GEN+EPI",
                                                                fifelse(FeatureModel %in% c(genepitx_models), "GEN+EPI+Tx",
                                                                        "wrong")))))))]

catalog_report <- model_catalog[, .(FeatureModel, Catalog, Class, Omics, Features, FeatureSpace)] # OmicsGroup
catalog_report <- catalog_report[!FeatureModel %in% excluded_models]

setnames(catalog_report, 
         c("FeatureModel", "Catalog", "Class", "Omics", "Features", "FeatureSpace"),
         c("Model ID", "Approach", "Model Description", "Omics", "Features", "Group"))

catalog_report[, ApproachLabel := fcase(Approach == "GLOBAL",   "Global models",
                                        Approach == "FEATEX",   "Feature-family models",
                                        Approach == "EPIGEN",   "Genomic / Epigenomic models",
                                        Approach == "EPIVALUE", "EPI augmentation models",
                                        default = Approach)]

catalog_report[, ApproachLabel := factor(ApproachLabel, levels = c("Global models", "Feature-family models",
                                                                   "Genomic / Epigenomic models", 
                                                                   "EPI augmentation models"))]


theme_gt_sl <- function(gt_tbl, col_header = header_color, col_first = firstcol_color, header_text  = "white",
                        row_padding = 7, firstcol_align = "left", othercols_align = "left") {
  
  first_col <- names(gt_tbl[["_data"]])[1]
  other_cols <- names(gt_tbl[["_data"]])[-1]
  
  gt_tbl %>%
    tab_options(table.border.top.color = "white",
                table.border.bottom.color = "white",
                table.font.size = px(24),
                heading.align = "left",
                column_labels.font.weight = "bold",
                data_row.padding = px(row_padding),
                column_labels.padding = px(row_padding)
                # 
                # data_row.padding = px(5)
    ) %>%
    tab_style(style = list(cell_fill(color = col_header),
                           cell_text(color = header_text, weight = "bold")),
              locations = cells_column_labels()) %>%
    tab_style(style = list(cell_fill(color = col_first),
                           cell_text(weight = "bold")),
              locations = cells_body(columns = all_of(first_col))) %>%
    cols_align(align = firstcol_align, columns = all_of(first_col)) %>%
    cols_align(align = othercols_align, columns = all_of(other_cols)) %>%
    opt_row_striping()
}


theme_gt_omics <- function(gt_tbl, color, row_padding = 7){
  gt_tbl %>%
    theme_gt_sl(
      col_header = color, col_first = scales::alpha(color, .15), row_padding = row_padding)
}


theme_gt_resource <- function(gt_tbl, color){
  
  gt_tbl %>%
    cols_align(align = "center", columns = everything()) %>%
    tab_style(style = list(cell_fill(color = color),
                           cell_text(color = "white",weight = "bold")),
              locations = cells_column_labels()) %>%
    tab_style(style = cell_text(weight = "bold"),
              locations = cells_body(columns = 1)) %>%
    opt_row_striping()
}



theme_gt_report <- function(gt_tbl, stripe_color = "#F2F2F2", font_size = 18, row_padding = 8,
                            firstcol_align = "left", othercols_align = "center"){
  
  first_col <- names(gt_tbl[["_data"]])[1]
  other_cols <- names(gt_tbl[["_data"]])[-1]
  
  gt_tbl %>%
    
    # column labels
    tab_style(style = list(cell_fill(color = "white"), cell_text(weight = "bold")),
              locations = cells_column_labels()) %>%
    
    # first column bold
    tab_style(style = cell_text(weight = "bold"),
              locations = cells_body(columns = all_of(first_col))) %>%
    
    # explicit striping
    # tab_style(style = cell_fill(color = stripe_color),
    #           locations = cells_body(rows = seq(1, nrow(gt_tbl[["_data"]]), 2))) %>%
    opt_row_striping() %>%
    
    cols_align(align = firstcol_align, columns = all_of(first_col)) %>%
    cols_align(align = othercols_align, columns = all_of(other_cols)) %>%
    tab_options(table.font.size = px(font_size),
                data_row.padding = px(row_padding),
                column_labels.font.weight = "bold",
                column_labels.padding = px(row_padding))
}

add_report_spanner <- function(gt_tbl, label, color){
  
  gt_tbl %>%
    tab_spanner(label = label, columns = everything()) %>%
    tab_style(style = list(cell_fill(color = color),
                           cell_text(color = "white", weight = "bold",size = px(24))),
              locations = cells_column_spanners())
}


tbl_models <- catalog_report %>%
  arrange(ApproachLabel) %>%
  select(-Approach) %>%
  gt(groupname_col = "ApproachLabel") %>%
  cols_hide(ApproachLabel) %>%
  cols_width("Model ID" ~ px(300),
             "Model Description" ~ px(220),
             "Omics" ~ px(300),
             "Features" ~ px(450),
             "Group" ~ px(70)) %>%
  theme_gt_report(firstcol_align = "left",
                  othercols_align = "left")

for(grp in names(group_cols)) {
  
  tbl_models <- tbl_models %>%
    tab_style(style = list(cell_fill(color = group_cols[[grp]]),
                           cell_text(color = "white", weight = "bold")),
              locations = cells_row_groups(groups = grp))
  }


tbl_models

# gtsave(tbl_models, "/mnt/CCBdata/projects/SynthLeth/004_slmodels/model_catalog.html")



### ... 3.1.A. Overview PR-AUC----
best_models <- summary_dt_noweights[,   .SD[which.max(PR_AUC_mean)], by = Cancer][order(-PR_AUC_mean)]
best_models[, .(Cancer, DSM, Approach, ApproachLabel, FeatureModel, Learner, PR_AUC_mean)]

cancer_summary <- summary_dt_noweights[, .(BestPR = max(PR_AUC_mean, na.rm = TRUE)), by = .(Cancer, DSM)]
cancer_summary[, Cancer := factor(Cancer, levels = rev(cancers))]
cancer_summary[, TextColor := fifelse(BestPR < 0.7, "white", "black")]

approach_summary <- summary_dt_noweights[, .(BestPR = max(PR_AUC_mean)), by = .(Cancer, Approach, ApproachLabel)]
approach_summary[, Cancer := factor(Cancer, levels = rev(cancers))]
approach_summary[, TextColor := fifelse(BestPR < 0.7, "white", "black")]

lims <- range(c(cancer_summary$BestPR, approach_summary$BestPR), na.rm = TRUE)

cancer_perf <- summary_dt_noweights[, .(MeanPR = mean(PR_AUC_mean, na.rm = TRUE),
                                        BestPR = max(PR_AUC_mean, na.rm = TRUE)),
                                    by = Cancer][order(-BestPR)]

cancer_order <- cancer_perf[order(-BestPR), Cancer]
cancer_summary[, Cancer := factor(Cancer, levels = rev(cancer_order))]
approach_summary[, Cancer := factor(Cancer, levels = rev(cancer_order))]


p_cancersumm <- ggplot(cancer_summary, aes(DSM, Cancer, fill = BestPR)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.3f", BestPR), colour = TextColor)) +
  scale_fill_viridis_c(option = "magma", limits = lims) +
  scale_color_identity() +
  labs(fill = "Best PR") +
  theme_sl() +
  theme(legend.position = "right") +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))


p_approachsumm <- ggplot(approach_summary, aes(ApproachLabel, Cancer, fill = BestPR)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.3f", BestPR), colour = TextColor)) +
  scale_fill_viridis_c(option = "magma", limits = lims) +
  scale_color_identity() +
  labs(fill = "Best PR", x = "Approach") +
  theme_sl() +
  theme(legend.position = "right") +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))

# (p_cancersumm | p_approachsumm) +
#   plot_layout(guides = "collect")


p_cancerpr <- ggplot(cancer_perf, aes(BestPR, factor(Cancer, levels = rev(cancer_order)))) +
  geom_segment(aes(x = min(cancer_perf$BestPR), xend = BestPR, yend = factor(Cancer, levels = rev(cancer_order))),
               colour = "grey80") +
  geom_point(size = 3, colour = "#C44E75") +
  labs(y = "Cancer", x = "Best PR") +
  theme_sl()


p_heats <- (p_cancersumm | p_approachsumm) +
  plot_layout(widths = c(2, 3))

# (p_cancerpr | p_heats) +
#   plot_layout(guides = "collect", widths = c(1, 5))



### ... 3.1.B. Overview ROC-AUC----
best_models_roc <- summary_dt_noweights[,   .SD[which.max(ROC_AUC_mean)], by = Cancer][order(-ROC_AUC_mean)]
best_models_roc[, .(Cancer, DSM, Approach, FeatureModel, Learner, ROC_AUC_mean)]

cancer_summary_roc <- summary_dt_noweights[, .(BestROC = max(ROC_AUC_mean, na.rm = TRUE)), by = .(Cancer, DSM)]
cancer_summary_roc[, Cancer := factor(Cancer, levels = rev(cancers))]
cancer_summary_roc[, TextColor := fifelse(BestROC < 0.7, "white", "black")]

approach_summary_roc <- summary_dt_noweights[, .(BestROC = max(ROC_AUC_mean)), by = .(Cancer, Approach, ApproachLabel)]
approach_summary_roc[, Cancer := factor(Cancer, levels = rev(cancers))]
approach_summary_roc[, TextColor := fifelse(BestROC < 0.7, "white", "black")]

lims_roc <- range(c(cancer_summary_roc$BestROC, approach_summary_roc$BestROC), na.rm = TRUE)

cancer_perf_roc <- summary_dt_noweights[, .(MeanROC = mean(ROC_AUC_mean, na.rm = TRUE),
                                            BestROC = max(ROC_AUC_mean, na.rm = TRUE)),
                                        by = Cancer][order(-BestROC)]

cancer_order_roc <- cancer_perf_roc[order(-BestROC), Cancer]
cancer_summary_roc[, Cancer := factor(Cancer, levels = rev(cancer_order_roc))]
approach_summary_roc[, Cancer := factor(Cancer, levels = rev(cancer_order_roc))]


p_cancersumm_roc <- ggplot(cancer_summary_roc, aes(DSM, Cancer, fill = BestROC)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.3f", BestROC), colour = TextColor)) +
  scale_fill_viridis_c(option = "magma", limits = lims_roc) +
  scale_color_identity() +
  labs(fill = "Best ROC") +
  theme_sl() +
  theme(legend.position = "right") +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))


p_approachsumm_roc <- ggplot(approach_summary_roc, aes(ApproachLabel, Cancer, fill = BestROC)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.3f", BestROC), colour = TextColor)) +
  scale_fill_viridis_c(option = "magma", limits = lims_roc) +
  scale_color_identity() +
  labs(fill = "Best ROC", x = "Approach") +
  theme_sl() +
  theme(legend.position = "right") +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))

# (p_cancersumm_roc | p_approachsumm_roc) +
#   plot_layout(guides = "collect")


p_cancerroc <- ggplot(cancer_perf_roc, aes(BestROC, factor(Cancer, levels = rev(cancer_order_roc)))) +
  geom_segment(aes(x = min(cancer_perf_roc$BestROC), xend = BestROC, yend = factor(Cancer, levels = rev(cancer_order_roc))),
               colour = "grey80") +
  geom_point(size = 3, colour = "#C44E75") +
  labs(y = "Cancer", x = "Best ROC") +
  theme_sl()


p_heats_roc <- (p_cancersumm_roc | p_approachsumm_roc) +
  plot_layout(widths = c(2, 3))

# (p_cancerroc | p_heats_roc) +
#   plot_layout(guides = "collect", widths = c(1, 5))


((p_cancerpr | p_heats) + plot_layout(guides = "collect", widths = c(1, 5))) /
    ((p_cancerroc | p_heats_roc) + plot_layout(guides = "collect", widths = c(1, 5)))





## 4. Best models ------------------------------------------------------------------------------------------------------
## Remove models that should not compete
results_dt <- merge(summary_dt_noweights,
                    model_catalog[, .(FeatureModel, Label, ShortLabel, Catalog, OmicsGroup, FeatureSpace, FeatureSpaceTx, Omics, Features)],
                    by = c("FeatureModel"), all.x = TRUE)

results_dtHYB <- results_dt[!FeatureModel %in% excluded_models]
results_dt <- results_dt[!FeatureModel %in% excluded_models & !grepl("^HYB_", FeatureModel)]

## boxplots
results_dt_bp <- copy(results_dt)
results_dt_bp[, FeatureSpace := factor(FeatureSpace, levels = c("GEN", "EPI", "GEN+EPI"))]
results_dt_bp[, Cancer := factor(Cancer, levels = (cancers))]

# omicsgroup_cols <- c(GEN       = "#2CA25F",
#                      EPI       = "#7E57C2",
#                      "EPI-informed"       = "#7E57C2",
#                      "GEN+EPI" = "#CC79A7")

# omicsgroup_cols <- c(GEN            = "#5B7BE3",   # blue
#                      Tx             = "#2CA25F",   # RNA/expression green
#                      EPI            = "#7E57C2",   # methylation purple
#                      "EPI-informed" = "#C05AA5",
#                      "GEN+EPI"      = "#C05AA5"    # integrated pink
#                      )

omicsgroup_cols <- c(
  GEN            = "#5B7BE3",
  Tx             = "#2CA25F",
  EPI            = "#7E57C2",
  "EPI-informed" = "#D97706",
  "GEN+EPI"      = "#F28E2B"
)

# omicsgroup_cols <- c(
#   GEN            = "#5B7BE3",
#   Tx             = "#2CA25F",
#   EPI            = "#F28E2B",
#   "EPI-informed" = "#D97706",
#   "GEN+EPI"      = "#7E57C2"
# )

# curve_cols <- c(
#   GEN = "#5B7BE3",
#   "EPI-informed" ="#E07A14"
# )

# omicsgroup_cols <- c(
#   GEN       = "#5B7BE3",
#   Tx        = "#2CA25F",
#   EPI       = "#7E57C2",
#   "GEN+EPI" = "#CC79A7"
# )


learner_cols <- c(
  EN  = "#9C755F",
  RF  = "#76B7B2",
  XGB = "#CC79A7"
)



# 
# curve_cols <- c(
#   GEN = "#5B7BE3",
#   "EPI-informed" = "#D4558D"
# )
# 
# 
# curve_cols <- c(
#   "GEN"          = "#5B7BE3", # "#4F6BED",  
#   "EPI-informed" = "#C05AA5"
# )
# 
# curve_cols <- c(
#   GEN            = "#2D6F9F",
#   "EPI-informed" = "#7E57C2"
# )
# 
# curve_cols <- c(
#   GEN = "#4E79A7",
#   "EPI-informed" = "#CC79A7"
# )
# # learner_cols <- c(
# #   EN  = "#8A7768",  # warm brown-grey
# #   RF  = "#5B7BE3",  # brighter violet
# #   XGB = "#F28E2B"   # orange
# # )
# 
# 
# # learner_cols <- c(
# #   RF  = "#0072B2",
# #   XGB = "#E69F00",
# #   EN = "#4D4D4D"
# # )
# 
# 
# # learner_cols <- c(
# #   EN  = "#7C6A58",
# #   RF  = "#AA7AE6",
# #   XGB = "#E69538"
# # )
# 
# # learner_cols <- c(
# #   EN  = "#8E7C6D",
# #   RF  = "#76B7B2",
# #   XGB = "#F28E2B"
# # )
# 
# 
# # learner_cols <- c(
# #   EN  = "#8A7768",
# #   RF  = "#6E9BC3",  # blue-grey
# #   XGB = "#F28E2B"
# # )
# # model_counts <- results_dt_bp[, .N, by = FeatureSpace]
# # 
# # ggplot(model_counts, aes(FeatureSpace, N, fill = FeatureSpace)) +
# #   geom_col(width = 0.7) +
# #   geom_text(aes(label = N), vjust = -0.4, size = 5) +
# #   scale_fill_manual(values = omicsgroup_cols) +
# #   scale_x_discrete(labels = c(GEN = "GEN", EPI = "EPI", "GEN+EPI" = "GEN\n+ EPI")) +
# #   labs(x = "Feature space", y = "Number of models", ill = "Feature space") +
# #   theme_sl()

feature_counts <- unique(results_dt_bp[, .(FeatureModel, FeatureSpace)])[, .N, by = FeatureSpace]

p_featuresbar <- ggplot(feature_counts, aes(FeatureSpace, N, fill = FeatureSpace)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = N), vjust = -0.4, size = 4) +
  # coord_cartesian(ylim = c(0, 75)) +
  scale_fill_manual(values = omicsgroup_cols) +
  scale_y_continuous(breaks = seq(0, 120, 20), limits = c(0, 120), expand = expansion(mult = c(0, 0.02))) +
  # scale_x_discrete(labels = c(GEN = "GEN", EPI = "EPI", "GEN+EPI" = " GEN\n+ EPI")) +
  labs(x = "Feature space", y = "Unique models", fill = "Feature space") +
  theme_sl()



# p_pr_omics <- ggplot(results_dt_bp, aes(FeatureSpace, PR_AUC_mean, fill = FeatureSpace)) +
#   geom_violin(alpha = 0.8, trim = FALSE) +
#   # geom_boxplot(width = 0.10, outlier.shape = NA, fill = "white", alpha = 0.8) +
#   geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
#   facet_grid(DSM ~ Cancer) +
#   scale_fill_manual(values = omicsgroup_cols) +
#   scale_x_discrete(labels = c(GEN = "GEN", EPI = "EPI", "GEN+EPI" = " GEN\n+ EPI")) +
#   labs(y = "PR-AUC", x = "Feature space", fill = "Feature space") +
#   theme_bw(base_size = 12) +
#   theme(axis.title = element_text(face = "bold"),
#         axis.text = element_text(colour = "black"),
#         legend.position = "top",
#         legend.title = element_text(face = "bold"),
#         strip.background = element_rect(fill = "white", colour = "black"),
#         strip.text = element_text(face = "bold"))


# p_pr_omics

p_pr_omics <- ggplot(results_dt_bp, aes(FeatureSpace, PR_AUC_mean)) +
  geom_violin(fill = "white", colour = "grey50", alpha = 1, trim = FALSE) +
  # geom_boxplot(width = 0.10, outlier.shape = NA, fill = "white", alpha = 0.8) +
  geom_jitter(aes(colour = Learner), alpha = 0.7, width = 0.15, size = 0.8) +
  facet_grid(DSM ~ Cancer, scales = "free_y") +
  # facet_grid(DSM ~ Cancer) +
  # scale_fill_manual(values = omicsgroup_cols) +
  scale_colour_manual(values = learner_cols,
                      guide = guide_legend(override.aes = list(shape = 15, size = 5, alpha = 1))) +
  scale_x_discrete(labels = c(GEN = "GEN", EPI = "EPI", "GEN+EPI" = " GEN\n+ EPI")) +
  labs(y = "PR-AUC", x = "Feature space", colour = "Algorithm") +
  theme_bw(base_size = 12) +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        legend.position = "top",
        legend.title = element_text(face = "bold"),
        strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(face = "bold"))

library(ggpubr)



results_dt_bp[, FeatureGroup := ifelse(FeatureSpace == "GEN", "GEN", "EPI-informed")]

# sig_dt <- results_dt_bp[,
#                         .(pvalue = wilcox.test(PR_AUC_mean[FeatureGroup == "GEN"],
#                                                PR_AUC_mean[FeatureGroup == "EPI-informed"])$p.value),
#                         by = .(Cancer, DSM)]
# 
# sig_dt[, stars := fifelse(pvalue < 1e-4, "****", 
#                           fifelse(pvalue < 1e-3, "***",
#                                   fifelse(pvalue < 1e-2, "**",
#                                           fifelse(pvalue < 5e-2, "*", "ns"))))]
# 
# sig_pos <- results_dt_bp[,
#                          .(y = max(PR_AUC_mean, na.rm = TRUE) + 0.03),
#                          by = .(Cancer, DSM)
#                          ]
# 
# sig_dt <- merge(sig_dt, sig_pos)
# 
# 
# p_pr_omics + 
#   geom_text(data = sig_dt, aes(x = 2, y = y, label = stars),
#             inherit.aes = FALSE, fontface = "bold", size = 3)

















p_pr_learners <- ggplot(results_dt_bp, aes(Learner, PR_AUC_mean, fill = Learner)) +
  geom_violin(alpha = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  scale_fill_manual(values = learner_cols) +
  facet_grid(DSM ~ FeatureSpace) +
  labs(y = "PR-AUC", x = "Algorithm", fill = "Algorithm") +
  theme_bw(base_size = 12) +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        legend.position = "none",
        legend.title = element_text(face = "bold"),
        strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(face = "bold"))



# p_pr_learners

p_pr_learners2 <- ggplot(results_dt_bp, aes(FeatureSpace, PR_AUC_mean, fill = FeatureSpace)) +
  geom_violin(alpha = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  scale_fill_manual(values = omicsgroup_cols) +
  scale_x_discrete(labels = c(GEN = "GEN", EPI = "EPI", "GEN+EPI" = " GEN\n+ EPI")) +
  facet_grid(DSM ~ Learner) +
  labs(y = "PR-AUC", x = "Feature space", fill = "Feature space") +
  theme_bw(base_size = 12) +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        legend.position = "none",
        legend.title = element_text(face = "bold"),
        strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(face = "bold")) +
  guides(fill = "none")


# 
# p_roc_omics <- ggplot(results_dt_bp, aes(FeatureSpace, ROC_AUC_mean, fill = FeatureSpace)) +
#   geom_violin(alpha = 0.8, trim = FALSE) +
#   # geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", alpha = 0.8) +
#   geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
#   facet_grid(DSM ~ Cancer) +
#   scale_fill_manual(values = omicsgroup_cols) +
#   scale_x_discrete(labels = c(GEN = "GEN", EPI = "EPI", "GEN+EPI" = " GEN\n+ EPI")) +
#   labs(y = "ROC-AUC", x = "Feature space", fill = "Feature space") +
#   theme_bw(base_size = 12) +
#   theme(axis.title = element_text(face = "bold"),
#         axis.text = element_text(colour = "black"),
#         legend.position = "top",
#         legend.title = element_text(face = "bold"),
#         strip.background = element_rect(fill = "white", colour = "black"),
#         strip.text = element_text(face = "bold"))

# p_roc_omics

p_roc_omics <- ggplot(results_dt_bp, aes(FeatureSpace, ROC_AUC_mean)) +
  geom_violin(fill = "white", colour = "grey50", alpha = 1, trim = FALSE) +
  # geom_boxplot(width = 0.10, outlier.shape = NA, fill = "white", alpha = 0.8) +
  geom_jitter(aes(colour = Learner), alpha = 0.7, width = 0.15, size = 0.8) +
  facet_grid(DSM ~ Cancer, scales = "free_y") +
  # facet_grid(DSM ~ Cancer) +
  # scale_fill_manual(values = omicsgroup_cols) +
  scale_colour_manual(values = learner_cols,
                      guide = guide_legend(override.aes = list(shape = 15, size = 5, alpha = 1))) +
  scale_x_discrete(labels = c(GEN = "GEN", EPI = "EPI", "GEN+EPI" = " GEN\n+ EPI")) +
  labs(y = "PR-AUC", x = "Feature space", colour = "Algorithm") +
  theme_bw(base_size = 12) +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        legend.position = "top",
        legend.title = element_text(face = "bold"),
        strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(face = "bold"))


p_roc_learners <- ggplot(results_dt_bp, aes(Learner, ROC_AUC_mean, fill = Learner)) +
  geom_violin(alpha = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  scale_fill_manual(values = learner_cols) +
  facet_grid(DSM ~ FeatureSpace) +
  labs(y = "ROC-AUC", x = "Algorithm", fill = "Algorithm") +
  theme_bw(base_size = 12) +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        legend.position = "top",
        legend.title = element_text(face = "bold"),
        strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(face = "bold")) +
  guides(fill = "none")



p_roc_learners2 <- ggplot(results_dt_bp, aes(FeatureSpace, ROC_AUC_mean, fill = FeatureSpace)) +
  geom_violin(alpha = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  scale_fill_manual(values = omicsgroup_cols) +
  scale_x_discrete(labels = c(GEN = "GEN", EPI = "EPI", "GEN+EPI" = " GEN\n+ EPI")) +
  facet_grid(DSM ~ Learner) +
  labs(y = "ROC-AUC", x = "Feature space", fill = "Feature space") +
  theme_bw(base_size = 12) +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        legend.position = "top",
        legend.title = element_text(face = "bold"),
        strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(face = "bold")) +
  guides(fill = "none")


# p_roc_learners



### ... 4.2. Compare learners ----
learner_wide <- dcast(results_dt_bp,
                      Cancer + DSM + FeatureModel + FeatureSpace ~ Learner,
                      value.var = "PR_AUC_mean")

learner_wide[, "XGB vs EN" := XGB - EN]
learner_wide[, "RF vs EN" := RF - EN]
learner_wide[, "RF vs XGB" := RF - XGB]

summary(learner_wide[, .("RF vs EN", "RF vs XGB", "EN vs XGB")], na.rm = TRUE)

learner_long <- melt(learner_wide, measure.vars = c("XGB vs EN", "RF vs EN", "RF vs XGB"))
meds <- learner_long[, .(med = median(value, na.rm = TRUE)), by = variable]

med_labels <- meds[, setNames(sprintf("%s\n(Median = %.3f)", variable, med), variable)]

p_deltalearner <- ggplot(learner_long, aes(variable, value)) +
  geom_violin(fill = "grey90") +
  geom_boxplot(width = 0.15) +
  geom_hline(yintercept = 0, linetype = 2)+
  # geom_text(data = meds, aes(variable, med, label = sprintf("Median = %.3f", med)), inherit.aes = FALSE) +
  scale_x_discrete(labels = med_labels) +
  # scale_x_discrete(labels = c("XGB vs EN" = " XGB\n vs\nEN",
  #                             "RF vs EN" = "RF\nvs\nEN",
  #                             "RF vs XGB" = " RF\n vs\nXGB")) +
  labs(y = "Δ PR-AUC", x = "") +
  theme_sl() +
  theme(axis.text = element_text(size = 10))

p_deltalearner


library(rstatix)
library(data.table)

# test whether median delta differs from 0
stat_delta <- learner_long[,
                           .(p = wilcox.test(value, mu = 0)$p.value),
                           by = variable]

stat_delta[, p.adj := p.adjust(p, method = "BH")]
stat_delta[, label := fifelse(p.adj < 1e-4, "****",
                              fifelse(p.adj < 1e-3, "***",
                                      fifelse(p.adj < 1e-2, "**",
                                              fifelse(p.adj < 0.05, "*", "ns"))))]

# place stars above violins
stat_delta[, y := max(learner_long$value, na.rm = TRUE) * 1.15]

p_deltalearner +
  geom_text(data = stat_delta, aes(variable, y, label = sprintf("p = %.2e", p)), inherit.aes = FALSE)
  



learner_wide_roc <- dcast(results_dt_bp,
                          Cancer + DSM + FeatureModel + FeatureSpace ~ Learner,
                          value.var = "ROC_AUC_mean")

learner_wide_roc[, "XGB vs EN" := XGB - EN]
learner_wide_roc[, "RF vs EN" := RF - EN]
learner_wide_roc[, "RF vs XGB" := RF - XGB]

learner_long_roc <- melt(learner_wide_roc, measure.vars = c("XGB vs EN", "RF vs EN", "RF vs XGB"))
meds_roc <- learner_long_roc[, .(med = median(value)), by = variable]

p_deltalearner_roc <- ggplot(learner_long_roc, aes(variable, value)) +
  geom_violin(fill = "grey90") +
  geom_boxplot(width = 0.15) +
  geom_hline(yintercept = 0, linetype = 2)+
  geom_text(data = meds_roc, aes(variable, med, label = sprintf("%.3f", med)), vjust = -1, inherit.aes = FALSE) +
  scale_x_discrete(labels = c("XGB vs EN" = " XGB\n vs\nEN",
                              "RF vs EN" = "RF\nvs\nEN",
                              "RF vs XGB" = " RF\n vs\nXGB")) +
  labs(y = "Δ ROC-AUC", x = "") +
  theme_sl()

p_deltalearner_roc








delta_fs <- results_dt_bp[,
                          .(PR = median(PR_AUC_mean, na.rm = TRUE)),
                          by = .(Cancer, DSM, Learner, FeatureSpace)]

delta_fs <- dcast(delta_fs,
                  Cancer + DSM + Learner ~ FeatureSpace,
                  value.var = "PR")

delta_fs[, `EPI vs GEN` := EPI - GEN]
delta_fs[, `GEN+EPI vs EPI` := `GEN+EPI` - EPI]
delta_fs[, `GEN+EPI vs GEN` := `GEN+EPI` - GEN]


delta_fs_long <- melt(delta_fs, measure.vars = c("EPI vs GEN", "GEN+EPI vs EPI", "GEN+EPI vs GEN"))
meds_fs <- delta_fs_long[, .(med = median(value, na.rm = TRUE)), by = variable]
med_fs_labels <- meds_fs[, setNames(sprintf("%s\n(Median = %.3f)", variable, med), variable)]


delta_fs[,
         lapply(.SD, median, na.rm = TRUE),
         .SDcols = c("EPI vs GEN", "GEN+EPI vs EPI", "GEN+EPI vs GEN")]

fs_med <- results_dt_bp[,
                        .(PR = median(PR_AUC_mean)),
                        by = .(Cancer, DSM, Learner, FeatureSpace)]

ggplot(delta_fs_long, aes(variable, value)) +
  geom_violin(fill = "grey90") +
  geom_boxplot(width = 0.15) +
  geom_hline(yintercept = 0, linetype = 2)+
  # geom_text(data = meds, aes(variable, med, label = sprintf("Median = %.3f", med)), inherit.aes = FALSE) +
  scale_x_discrete(labels = med_fs_labels) +
  # scale_x_discrete(labels = c("XGB vs EN" = " XGB\n vs\nEN",
  #                             "RF vs EN" = "RF\nvs\nEN",
  #                             "RF vs XGB" = " RF\n vs\nXGB")) +
  labs(y = "Δ PR-AUC", x = "") +
  theme_sl() +
  theme(axis.text = element_text(size = 10))



wilcox.test(delta_fs_long[variable=="GEN+EPI vs GEN"]$value,
            mu = 0)

# Wilcoxon signed rank test with continuity
# correction
# 
# data:  delta_fs_long[variable == "GEN+EPI vs GEN"]$value
# V = 2946, p-value = 0.0003024
# alternative hypothesis: true location is not equal to 0

wilcox.test(delta_fs_long[variable=="EPI vs GEN"]$value,
            mu = 0)


results_dt_bp[,
              .(MedianPR = median(PR_AUC_mean)),
              by = Cancer][order(-MedianPR)]


results_dt_bp[,
              .(MedianPR = median(PR_AUC_mean)),
              by = .(Cancer,DSM)][order(-MedianPR)]

# Wilcoxon signed rank test with continuity
# correction
# 
# data:  delta_fs_long[variable == "EPI vs GEN"]$value
# V = 2513, p-value = 0.06134
# alternative hypothesis: true location is not equal to 0



# 
# delta_fs <- dcast(results_dt_bp,
#                   Cancer + DSM + Learner ~ FeatureSpace,
#                   value.var = "PR_AUC_mean")
# 
# delta_fs[, "EPI vs GEN" := EPI - GEN]
# delta_fs[, "GEN+EPI vs EPI" := `GEN+EPI` - EPI]
# delta_fs[, "GEN+EPI vs GEN" := `GEN+EPI` - GEN]
# 
# summary(delta_fs[, .("EPI vs GEN", "GEN+EPI vs EPI", "GEN+EPI vs GEN")])
# 
# delta_fs_long <- melt(delta_fs, measure.vars = c("EPI vs GEN", "GEN+EPI vs EPI", "GEN+EPI vs GEN"))
# meds_fs <- delta_fs_long[, .(med = median(value)), by = variable]
# # 
# 
# delta_fs_long <- rbindlist(list(delta_fs[,
#                                          .(Comparison = "EPI vs GEN",
#                                            Delta = EPI - GEN) ],
#                                 delta_fs[, .(Comparison = "GEN+EPI vs EPI",
#                                              Delta = `GEN+EPI` - EPI)],
#                                 delta_fs[,
#                                          .(Comparison = "GEN+EPI vs GEN",
#                                            Delta = `GEN+EPI` - GEN)]
# ))
# 
# p_deltafs <- ggplot(delta_fs_long, aes(Comparison, Delta)) +
#   geom_violin(fill = "grey90") +
#   geom_boxplot(width = 0.15) +
#   geom_hline(yintercept = 0, linetype = 2) +
#   geom_text(data = meds_fs, aes(variable, med, label = sprintf("%.3f", med)), vjust = -1, inherit.aes = FALSE) +
#   # scale_x_discrete(labels = c("RF vs EN" = "RF\nvs\nEN",
#   #                             "RF vs XGB" = " RF\n vs\nXGB",
#   #                             "EN vs XGB" = " EN\n vs\nXGB")) +
#   labs(y = "Δ PR-AUC", x = "") +
#   theme_sl()
# 
# p_deltafs
# 
# fs_med <- results_dt_bp[
#   ,
#   .(PR = median(PR_AUC_mean)),
#   by = .(Cancer, DSM, Learner, FeatureSpace)
# ]
# 
# delta_fs <- dcast(
#   fs_med,
#   Cancer + DSM + Learner ~ FeatureSpace,
#   value.var = "PR"
# )












# p_bottom <- (p_genepi_heatmap | p_pr_learners | p_deltalearner) +
#     plot_layout(widths = c(2.5, 1.5, 1))
# 
# (p_pr_omics / p_bottom) +
#   plot_layout(heights = c(2, 1.5))

comparisons <- list(c("EN", "RF"),
                    c("RF", "XGB"),
                    c("EN", "XGB"))

comparisons2 <- list(c("GEN", "EPI"),
                     c("EPI", "GEN+EPI"),
                     c("GEN", "GEN+EPI"))

# kw_B <- results_dt_bp[,
#                       .(pvalue = kruskal.test(PR_AUC_mean ~ FeatureSpace)$p.value),
#                       by = .(DSM, Learner)]
# kw_B[, stars :=
#        fifelse(pvalue < 1e-4, "****",
#                fifelse(pvalue < 1e-3, "***",
#                        fifelse(pvalue < 1e-2, "**",
#                                fifelse(pvalue < 0.05, "*", "ns")))) ]
# 
# pos_B <- results_dt_bp[,
#                        .(y = max(PR_AUC_mean, na.rm = TRUE) + 0.05),
#                        by = .(DSM, Learner)]
# 
# kw_B <- merge(kw_B, pos_B)
# 
# p_pr_learners +
#   geom_text(data = kw_B, aes(x = 2, y = y, label = stars),
#             inherit.aes = FALSE, fontface = "bold", size = 4)



comparisons_fs <- list(c("GEN", "EPI"),
                       c("EPI", "GEN+EPI"),
                       c("GEN", "GEN+EPI"))

p_pr_omics +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))) +
  stat_compare_means(comparisons = comparisons_fs, method = "wilcox.test",
                     label = "p.signif", size = 3, step.increase = 0.1)


p_featuresbar  <- p_featuresbar  + labs(tag = "A")
p_pr_learners2 <- p_pr_learners2 + labs(tag = "B") 
p_pr_learners  <- p_pr_learners  + labs(tag = "C")
p_deltalearner <- p_deltalearner + labs(tag = "D")
p_pr_omics     <- p_pr_omics     + labs(tag = "E") + theme(plot.tag.position = c(0, 1.05))


p_top <- (p_featuresbar | p_pr_learners2 | p_pr_learners + guides(fill = "none") |
            p_deltalearner +
            geom_text(data = stat_delta[label != "ns"], aes(variable, y, label = label),
                      fontface = "bold", size = 5, inherit.aes = FALSE)) +
  plot_layout(widths =  c(1.3, 2.3, 2.3, 1.3)) &
  theme(plot.tag.position = c(0, 0.88))

(p_top / p_pr_omics) +
  plot_layout(heights = c(1, 1.5), guides = "collect") &
  theme(legend.position = "top",
        legend.margin = margin(b = 10),
        legend.box.margin = margin(b = 10),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 10),
        plot.tag = element_text(face = "bold", size = 16))


library(rstatix)

# (p_pr_learners2 +
#   coord_cartesian(ylim = c(0.25, 1), ) +
#   stat_compare_means(comparisons = comparisons2, method = "wilcox.test",
#                      label = "p.signif", step.increase = 0.08, vjust = 0.25, size = 3)) |
#   (p_pr_learners +
#      coord_cartesian(ylim = c(0.25, 1), ) +
#      stat_compare_means(comparisons = comparisons, method = "wilcox.test",
#                         label = "p.signif", step.increase = 0.08, vjust = 0.25, size = 3) 
#   )

p2_featuresbar  <- p_featuresbar  + labs(tag = "A") + theme(plot.tag.position = c(0, 0.8))
p2_deltalearner <- p_deltalearner  + 
  geom_text(data = stat_delta, aes(variable, y, label = sprintf("p = %.2e", p)), inherit.aes = FALSE) + 
  labs(tag = "B") + theme(plot.tag.position = c(0, 0.8))
p2_pr_learners2 <- p_pr_learners2 + labs(tag = "C") 
p2_pr_learners  <- p_pr_learners  + labs(tag = "D")
p2_pr_omics     <- p_pr_omics     + labs(tag = "E") + theme(plot.tag.position = c(0, 1.05))

p_top2 <- (p2_featuresbar |
             (p2_deltalearner) | 
             (p2_pr_learners2 +
                coord_cartesian(ylim = c(0.2, 1), ) +
                stat_compare_means(comparisons = comparisons2, method = "wilcox.test",
                                   label = "p.signif", step.increase = 0.11, vjust = 0.1, size = 3)) |
             (p2_pr_learners +
                coord_cartesian(ylim = c(0.2, 1), ) +
                stat_compare_means(comparisons = comparisons, method = "wilcox.test",
                                   label = "p.signif", step.increase = 0.11, vjust = 0.1, size = 3))
           ) +
  plot_layout(ncol = 2, nrow = 2, heights = c(1, 3), guides = "collect") &
  theme(legend.position = "top",
        legend.margin = margin(b = 2),
        legend.box.margin = margin(b = 20),
        # plot.tag.position = c(0, 0.88),
        plot.tag = element_text(face = "bold", size = 16))

p_top2 +
  plot_annotation(caption = "* p<0.05; ** p<0.01; *** p<0.001; **** p<0.0001")

p_pr_omics +
  labs(tag = "E") +
  theme(legend.position = "none",
        # plot.tag.position = c(0, 1.05),
        plot.tag = element_text(face = "bold", size = 16))

## 15 x 13
(p_top2) /
    (p_pr_omics +
       labs(tag = "E") +
       theme(legend.position = "none",
             # plot.tag.position = c(0, 1.05),
             plot.tag = element_text(face = "bold", size = 16))) +
  plot_layout(heights = c(2.5, 1)) 
  # Across most cancer types and DSM settings, EPI models substantially outperformed GEN models, whereas integrated GEN+EPI models provided limited gains beyond EPI alone.

# p_bottom_roc <- (p_genepi_heatmap_roc | p_roc_learners | p_deltalearner_roc) +
#   plot_layout(widths = c(2.5, 1.5, 1)) # c(2.5, 2, 1.5))
# 
# (p_roc_omics / p_bottom_roc) +
#   plot_layout(heights = c(2, 1.5))


p_top_roc <- (p_featuresbar | p_roc_learners2 | p_roc_learners | p_deltalearner_roc) +
  plot_layout(widths =  c(1.5, 2, 2, 1.5))

(p_top_roc / p_roc_omics) +
  plot_layout(heights = c(1.5, 2.5), guides = "collect") &
  theme(legend.position = "top")


library(lme4)

mod <- lmer(PR_AUC_mean ~ Learner +
              (1|Cancer) +
              (1|DSM) +
              (1|FeatureModel),
            data = results_dt_bp)
summary(mod)

# Linear mixed-effects modelling of PR-AUC revealed a strong learner effect. 
# Relative to elastic net, RF and XGB improved PR-AUC by approximately 0.135 points, while RF and XGB performed similarly.
# Variance decomposition indicated that DSM contributed more to performance variability than feature model or cancer type.

# mod2 <- lmer(
#   PR_AUC_mean ~ FeatureSpace + Learner +
#     (1|Cancer) +
#     (1|DSM) +
#     (1|FeatureModel),
#   data = results_dt_bp
# )
# 
# summary(mod2)
# 
# mod3 <- lmer(
#   PR_AUC_mean ~ FeatureSpace + Learner +
#     (1|Cancer) +
#     (1|DSM) +
#     (1|FeatureSpace:FeatureModel),
#   data = results_dt_bp
# )
# 
# summary(mod3)


### ... 4.3. Models performing similarly ----
# near_best_tbl <- results_dt[, {
#   best_pr <- max(PR_AUC_mean)
#   
#   .(NModels = .N,
#     BestPR = best_pr,
#     MedianPR = median(PR_AUC_mean),
#     IQR_PR = IQR(PR_AUC_mean),
#     NWithin005 = sum(PR_AUC_mean >= best_pr - 0.005),
#     PctWithin005 = 100 * mean(PR_AUC_mean >= best_pr - 0.005))
#   },
#   by = .(Cancer, DSM, OmicsGroup) ]
# 
# delta_tbl <- results_dt[, {
#   best_pr <- max(PR_AUC_mean)
#   
#   .(MedianDelta = median(best_pr - PR_AUC_mean),
#     P90Delta = quantile(best_pr - PR_AUC_mean, 0.9),
#     MaxDelta = max(best_pr - PR_AUC_mean))
#   },
#   by = .(Cancer, DSM, OmicsGroup) ]
# 
# near_best_tbl[, TextCol := ifelse(PctWithin005 < mean(range(near_best_tbl$PctWithin005)), "white", "black")]
# delta_tbl[, TextCol := ifelse(MedianDelta > mean(range(delta_tbl$MedianDelta)), "white", "black")]
# 
# near_best_tbl[, Cancer := factor(Cancer, levels = rev(cancers))]
# delta_tbl[, Cancer := factor(Cancer, levels = rev(cancers))]
# 
# p_modelin005 <- ggplot(near_best_tbl, aes(DSM, Cancer, fill = PctWithin005)) +
#   geom_tile(color = "white") +
#   geom_text(aes(label = sprintf("%.0f%%", PctWithin005), colour = TextCol)) +
#   facet_wrap(~ OmicsGroup) +
#   scale_fill_viridis_c(option = "magma") +
#   scale_colour_identity() +
#   labs(fill = "% Models within 0.005 (PR-AUC)") +
#   theme_sl() +
#   guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))
# 
# p_mediandelta <- ggplot(delta_tbl, aes(DSM, Cancer, fill = MedianDelta)) +
#   geom_tile(color = "white") +
#   geom_text(aes(label = sprintf("%.3f", MedianDelta), colour = TextCol)) +
#   facet_wrap(~ OmicsGroup) +
#   scale_fill_viridis_c(option = "magma", direction = -1) +
#   scale_colour_identity() +
#   labs(fill = "Median Δ PR-AUC") +
#   theme_sl() +
#   guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))

### ... 4.1. Compare feature space ----
comparison_stats <- results_dt_bp[, {
  
  pw <- combn(c("GEN", "EPI", "GEN+EPI"), 2, simplify = FALSE)
  
  rbindlist(lapply(pw, function(grp){
    
    x <- PR_AUC_mean[FeatureSpace == grp[1]]
    y <- PR_AUC_mean[FeatureSpace == grp[2]]
    
    data.table(Comparison = paste(grp[2], "vs", grp[1]),
               DeltaMedian = median(y) - median(x),
               P = wilcox.test(y, x)$p.value)
  }))
}, by = .(Cancer, DSM)]

comparison_stats[, Padj := p.adjust(P, method = "BH"), by = .(Cancer, DSM)]
comparison_stats[order(Cancer, DSM, Comparison)]
comparison_stats[, Sig := fifelse(Padj < 0.001, "***",
                                  fifelse(Padj < 0.01,  "**",
                                          fifelse(Padj < 0.05,  "*", "")))]

comparison_stats[, Cancer := factor(Cancer, levels = rev(cancers))]

comparison_stats[, Comparison := factor(Comparison, levels = c("EPI vs GEN", "GEN+EPI vs EPI", "GEN+EPI vs GEN"),
                                        labels = c("EPI over GEN", "GEN+EPI over EPI", "GEN+EPI over GEN"))]

lim <- max(abs(comparison_stats$DeltaMedian))
comparison_stats[, txt_col := ifelse(abs(DeltaMedian) > lim * 0.45, "white", "black")]

p_genepi_heatmap <- ggplot(comparison_stats, aes(DSM, Cancer, fill = DeltaMedian)) +
  geom_tile() +
  # geom_text(aes(label = paste0(sprintf("%.3f", DeltaMedian), "\n", Sig)), size = 3) +
  # geom_text(aes(label = ifelse(Sig == "", sprintf("%.3f", DeltaMedian),
  #                              paste0(sprintf("%.3f", DeltaMedian), "\n", Sig)),
  #               colour = txt_col), size = 4) +
  geom_text(aes(label = Sig, colour = txt_col), size = 4) +
  scale_colour_identity() +
  facet_wrap(~ Comparison) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, name = "Median Δ PR-AUC", limits = c(-0.08, 0.08)) +
  theme_sl() +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        legend.position = "right",
        legend.title = element_text(face = "bold"),
        strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(face = "bold", size = 12),
        plot.caption = element_text(size = 8, hjust = 1)) +
  guides(fill = guide_colorbar(title.theme = element_text(face = "bold"))) +
  labs(caption = "Significance: * FDR < 0.05, ** FDR < 0.01, *** FDR < 0.001")

# p_genepi_heatmap



comparison_stats_roc <- results_dt_bp[, {
  
  pw <- combn(c("GEN", "EPI", "GEN+EPI"), 2, simplify = FALSE)
  
  rbindlist(lapply(pw, function(grp){
    
    x <- ROC_AUC_mean[FeatureSpace == grp[1]]
    y <- ROC_AUC_mean[FeatureSpace == grp[2]]
    
    data.table(Comparison = paste(grp[2], "vs", grp[1]),
               DeltaMedian = median(y) - median(x),
               P = wilcox.test(y, x)$p.value)
  }))
}, by = .(Cancer, DSM)]

comparison_stats_roc[, Padj := p.adjust(P, method = "BH"), by = .(Cancer, DSM)]
comparison_stats_roc[order(Cancer, DSM, Comparison)]
comparison_stats_roc[, Sig := fifelse(Padj < 0.001, "***",
                                      fifelse(Padj < 0.01,  "**",
                                              fifelse(Padj < 0.05,  "*", "")))]

comparison_stats_roc[, Cancer := factor(Cancer, levels = rev(cancers))]

comparison_stats_roc[, Comparison := factor(Comparison, levels = c("EPI vs GEN", "GEN+EPI vs EPI", "GEN+EPI vs GEN"),
                                            labels = c("EPI over GEN", "GEN+EPI over EPI", "GEN+EPI over GEN"))]

p_genepi_heatmap_roc <- ggplot(comparison_stats_roc, aes(DSM, Cancer, fill = DeltaMedian)) +
  geom_tile() +
  # geom_text(aes(label = paste0(sprintf("%.3f", DeltaMedian), "\n", Sig)), size = 3) +
  geom_text(aes(label = Sig), size = 4) +
  facet_wrap(~ Comparison) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, name = "Δ ROC-AUC") +
  theme_sl() +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        legend.position = "right",
        legend.title = element_text(face = "bold"),
        strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(face = "bold", size = 12))
# guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))

# p_genepi_heatmap_roc



near_best_tbl_mix <- results_dt[, {
  best_pr <- max(PR_AUC_mean)
  
  .(NModels = .N,
    BestPR = best_pr,
    MedianPR = median(PR_AUC_mean),
    IQR_PR = IQR(PR_AUC_mean),
    NWithin005 = sum(PR_AUC_mean >= best_pr - 0.005),
    PctWithin005 = 100 * mean(PR_AUC_mean >= best_pr - 0.005))
  },
  by = .(Cancer, DSM, FeatureSpace) ]

delta_tbl_mix <- results_dt[, {
  best_pr <- max(PR_AUC_mean)
  
  .(MedianDelta = median(best_pr - PR_AUC_mean),
    P90Delta = quantile(best_pr - PR_AUC_mean, 0.9),
    # GapOutside005 = best_pr - max(PR_AUC_mean[PR_AUC_mean < best_pr - 0.005]), 
    GapOutside005 = {
      outside <- PR_AUC_mean[PR_AUC_mean < best_pr - 0.005]
      if (length(outside) == 0)
        0
      else
        best_pr - max(outside)
    },
    
    MaxDelta = max(best_pr - PR_AUC_mean))
  },
  by = .(Cancer, DSM, FeatureSpace) ]

near_best_tbl_mix[, TextCol := ifelse(NWithin005 < mean(range(near_best_tbl_mix$NWithin005)), "white", "black")]
delta_tbl_mix[, TextCol := ifelse(GapOutside005 > mean(range(delta_tbl_mix$GapOutside005)), "white", "black")]

near_best_tbl_mix[, Cancer := factor(Cancer, levels = rev(cancers))]
delta_tbl_mix[, Cancer := factor(Cancer, levels = rev(cancers))]

p_modelin005_mix <- ggplot(near_best_tbl_mix, aes(DSM, Cancer, fill = NWithin005)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.0f", NWithin005), colour = TextCol), size = 4) +
  facet_wrap(~ FeatureSpace) +
  scale_fill_viridis_c(option = "magma") +
  scale_colour_identity() +
  labs(fill = "Optimal models\n(Δ PR-AUC ≤ 0.005)") +
  # labs(fill = "Near-optimal models\n(Δ PR-AUC ≤ 0.005)") +
  theme_sl() +
  theme(legend.position = "right") +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))

p_mediandelta_mix <- ggplot(delta_tbl_mix, aes(DSM, Cancer, fill = GapOutside005)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.3f", GapOutside005), colour = TextCol), size = 4) +
  facet_wrap(~ FeatureSpace) +
  scale_fill_viridis_c(option = "magma", direction = -1) +
  scale_colour_identity() +
  labs(fill = "Performance loss\n(Δ PR-AUC > 0.005)") +
  # labs(fill = "Performance gap\n(Δ PR-AUC > 0.005)") +
  theme_sl() +
  theme(legend.position = "right") +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))







### ... 4.4. Best parsimonius models ----
summary_dt_noweights[,
                     .(MedianSD = median(PR_AUC_sd),
                       MeanSD = mean(PR_AUC_sd))]

summary_dt_noweights[,
                     .(MedianSD = median(PR_AUC_sd),
                       MeanSD   = mean(PR_AUC_sd),
                       SD_Q25   = quantile(PR_AUC_sd, 0.25),
                       SD_Q75   = quantile(PR_AUC_sd, 0.75))]


best_models_sd <- summary_dt_noweights[,
                                       .SD[which.max(PR_AUC_mean)],
                                       by = .(Cancer, DSM)]

best_models_sd[,
               .(MedianSD = median(PR_AUC_sd),
                 MeanSD   = mean(PR_AUC_sd),
                 Q25      = quantile(PR_AUC_sd, 0.25),
                 Q75      = quantile(PR_AUC_sd, 0.75))]




delta_pr <- 0.005

# best_parsimonious_models_2g <- results_dt[, {
#   
#   best_pr <- max(PR_AUC_mean)
#   
#   candidates <- .SD[PR_AUC_mean >= best_pr - delta_pr]
#   
#   winner <- candidates[which.min(TotalFeatures)]
#   
#   winner[, DeltaPR := best_pr - PR_AUC_mean]
#   
#   winner
#   },
#   by = .(Cancer, DSM, OmicsGroup) ]
# 
# best_parsimonious_models_2g[order(-DeltaPR),
#                             .(Cancer, DSM, OmicsGroup, FeatureModel, TotalFeatures, PR_AUC_mean, DeltaPR)]
# 
# 
# best_roc_models <- results_dt[, .SD[which.max(ROC_AUC_mean)], by = .(Cancer, DSM, OmicsGroup)]
# 
# winner_tbl_2g <- dcast(best_parsimonious_models_2g[, .(Cancer, DSM, OmicsGroup,
#                                                     Winner = paste(Catalog, FeatureModel, Learner, sep = " | "),
#                                                     PRAUC = round(PR_AUC_mean, 3))],
#                     Cancer + DSM ~ OmicsGroup,
#                     value.var = c("Winner", "PRAUC"))
# 
# winning_runs_2g <- unique(
#   best_parsimonious_models_2g[, .(Cancer, DSM, OmicsGroup, Approach, FeatureModel, Label, ShortLabel, Learner, run)])
# 
# # curves_to_plot <- best_parsimonious_models_2g[, .(Cancer, DSM, OmicsGroup, Catalogs, FeatureModel, Learner, run)]
# # curves_to_plot[order(Cancer, DSM, OmicsGroup)]


best_parsimonious_models <- results_dt[, {
  best_pr <- max(PR_AUC_mean)
  candidates <- .SD[PR_AUC_mean >= best_pr - delta_pr]
  winner <- candidates[which.min(TotalFeatures)]
  winner[, DeltaPR := best_pr - PR_AUC_mean]
  winner
},
by = .(Cancer, DSM, FeatureSpace)]

best_parsimonious_models[order(-DeltaPR),
                         .(Cancer, DSM, FeatureSpace, FeatureSpaceTx, FeatureModel, TotalFeatures, PR_AUC_mean, DeltaPR)]


best_roc_models <- results_dt[, .SD[which.max(ROC_AUC_mean)], by = .(Cancer, DSM, FeatureSpace)]

winner_tbl <- dcast(best_parsimonious_models[, .(Cancer, DSM, FeatureSpace,
                                                 Winner = paste(Catalog, FeatureModel, Learner, sep = " | "),
                                                 PRAUC = round(PR_AUC_mean, 3))],
                    Cancer + DSM ~ FeatureSpace,
                    value.var = c("Winner", "PRAUC"))

winning_runs <- unique(
  best_parsimonious_models[, .(Cancer, DSM, FeatureSpace, FeatureSpaceTx, Approach, FeatureModel,
                               Label, ShortLabel, Learner, run)])

# 
# ## + HYB
# best_parsimonious_modelsHYB <- results_dtHYB[, {
#   
#   best_pr <- max(PR_AUC_mean)
#   
#   candidates <- .SD[PR_AUC_mean >= best_pr - delta_pr]
#   
#   winner <- candidates[which.min(TotalFeatures)]
#   
#   winner[, DeltaPR := best_pr - PR_AUC_mean]
#   
#   winner
# },
# 
# by = .(Cancer, DSM, OmicsGroup)]
# 
# best_parsimonious_modelsHYB[order(-DeltaPR), .(Cancer, DSM, OmicsGroup, FeatureModel, TotalFeatures, PR_AUC_mean, DeltaPR)]
# 
# 
# best_roc_modelsHYB <- results_dtHYB[, .SD[which.max(ROC_AUC_mean)], by = .(Cancer, DSM, OmicsGroup)]
# 
# 
# winner_tblHYB <- dcast(best_parsimonious_modelsHYB[, .(Cancer, DSM, OmicsGroup,
#                                                        Winner = paste(Catalog, FeatureModel, Learner, sep = " | "),
#                                                        PRAUC = round(PR_AUC_mean, 3))],
#                        Cancer + DSM ~ OmicsGroup,
#                        value.var = c("Winner", "PRAUC"))
# 
# winning_runsHYB <- unique(
#   best_parsimonious_modelsHYB[, .(Cancer, DSM, OmicsGroup, Approach, FeatureModel, Label, ShortLabel, Learner, run)])


best_parsm_delta <- dcast(best_parsimonious_models,
                          Cancer + DSM ~ FeatureSpace,
                          value.var = "PR_AUC_mean")

best_parsm_delta[, BestSingleSpace := pmax(GEN, EPI)]
best_parsm_delta[, Delta_INT := `GEN+EPI` - BestSingleSpace]
best_parsm_delta[, Delta_EPI := EPI - GEN]
best_parsm_delta[, TextCol := ifelse(Delta_INT > 0.02, "white", "black")]
best_parsm_delta[, Cancer := factor(Cancer, levels = rev(cancers))]
best_parsm_delta[, Delta_INT := pmax(0, Delta_INT)]
best_parsm_delta[, BestType := ifelse(GEN >= EPI, "GEN", "EPI")]
best_parsm_delta[, Label := paste0(sprintf("%.3f", Delta_INT), "\n", BestType)]
best_parsm_delta[, FillVal := ifelse(BestType == "GEN", Delta_INT, -Delta_INT)]

lim <- max(abs(best_parsm_delta$FillVal))

p_deltaINT <- ggplot(best_parsm_delta, aes(DSM, Cancer)) +
  geom_tile(aes(fill = FillVal), color = "white") +
  # geom_text(aes(label = Label)) +
  geom_text(aes(label = sprintf("%.03f", Delta_INT), colour = TextCol), size = 4) +
  # geom_text(aes(label = sprintf("%.03f", Delta_INT), colour = TextCol)) +
  # scale_fill_viridis_c(option = "magma", name ="Δ PR-AUC") +
  # scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
  #                      midpoint = 0, limits = c(-lim, lim)) +
  # scale_fill_manual(values = omicsgroup_cols) +
  # # scale_alpha_continuous(range = c(0.2, 1)) +
  # scale_alpha_continuous(range = c(0.2, 1), breaks = c(0, 0.01, 0.02, 0.03),
  #                        labels = scales::number_format(accuracy = 0.01)) +
  scale_fill_gradient2(low = omicsgroup_cols[[3]], mid = "white", high = omicsgroup_cols[[1]],
                       midpoint = 0, limits = c(-lim, lim), breaks = c(-lim, lim),
                       labels = c("EPI\n", "\nGEN"),
                       name = "GEN+EPI gain over\nbest parsimonious\nGEN/EPI model\n(Δ PR-AUC)") +
  scale_colour_identity() +
  labs(fill = "Best single space") +
  theme_sl() +
  theme(legend.position = "right") 



deltaINT_stat <- best_parsm_delta[,
                                  .(p = wilcox.test(Delta_INT, mu = 0)$p.value),
                                  by = .(Cancer, DSM)]


deltaINT_stat[, p.adj := p.adjust(p, method = "BH")]


p_deltaINT +
  geom_tile(data = deltaINT_stat[p.adj < 0.05],
            fill = NA,
            colour = "black",
            linewidth = 1)


best_parsm_delta[,
                 .(p = wilcox.test(Delta_INT, mu = 0)$p.value),
                 by = .(Cancer, DSM)]


best_parsm_delta[,
                 .(p.adj = p.adjust(Delta_INT, method = "BH")$p.value),
                 by = .(Cancer, DSM)]




# p_deltaINT <- ggplot(best_parsm_delta, aes(DSM, Cancer)) +
#   geom_tile(aes(fill = BestType, alpha = Delta_INT), color = "white") +
#   # geom_text(aes(label = Label)) +
#   geom_text(aes(label = sprintf("%.03f", Delta_INT), colour = TextCol)) +
#   # geom_text(aes(label = sprintf("%.03f", Delta_INT), colour = TextCol)) +
#   # scale_fill_viridis_c(option = "magma", name ="Δ PR-AUC") +
#   # scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
#   #                      midpoint = 0, limits = c(-lim, lim)) +
#   scale_fill_manual(values = omicsgroup_cols) +
#   # scale_alpha_continuous(range = c(0.2, 1)) +
#   scale_alpha_continuous(range = c(0.2, 1), breaks = c(0, 0.01, 0.02, 0.03),
#                          labels = scales::number_format(accuracy = 0.01)) +
#   scale_colour_identity() +
#   labs(fill = "Best single space", alpha = "GEN+EPI gain\n(Δ PR-AUC)") +
#   theme_sl() +
#   theme(legend.position = "right") +
#   # theme(legend.position = "right",
#   #       legend.box = "vertical",
#   #       legend.direction = "horizontal",
#   #       # legend.justification = "left",
#   #       # legend.box.just = "left",
#   #       legend.title.align = 0.5) +
#         # ) +
#   guides(fill = guide_legend(order = 1, title.position = "top"),
#          alpha = guide_legend(order = 2, title.position = "top"))


# p_deltaINT

# (p_modelin005_mix | p_mediandelta_mix | p_deltaINT) +
#   plot_layout(widths = c(3, 3, 1))

# 
# (p_modelin005_mix | p_deltaINT) +
#   plot_layout(widths = c(2, 1))
# 
# (p_genepi_heatmap | p_deltaINT)

# (p_genepi_heatmap | p_modelin005_mix | p_deltaINT | p_mediandelta_mix) +
#   plot_layout(ncol = 2, nrow = 2, widths = c(2, 2))

# (p_genepi_heatmap | p_modelin005_mix |
#     p_deltaINT | p_mediandelta_mix) +
#   plot_layout(ncol = 2, nrow = 2, widths = c(2, 2)) +
#   plot_annotation(tag_levels = "A",
#                   theme = theme(plot.tag = element_text(face = "bold", size = 16)))

p_genepi_heatmap  <- p_genepi_heatmap  + labs(tag = "A", x = NULL) + theme(legend.title = element_text(size = 11),
                                                                           legend.text = element_text(size = 10))
p_modelin005_mix  <- p_modelin005_mix  + labs(tag = "C", x = NULL) + theme(legend.title = element_text(size = 11),
                                                                           legend.text = element_text(size = 10))
p_deltaINT        <- p_deltaINT        + labs(tag = "B", x = NULL) + theme(legend.title = element_text(size = 11),
                                                                           legend.text = element_text(size = 10))
p_mediandelta_mix <- p_mediandelta_mix + labs(tag = "D", x = NULL) + theme(legend.title = element_text(size = 11),
                                                                           legend.text = element_text(size = 10))
# 
# (p_genepi_heatmap | p_modelin005_mix |
#     p_deltaINT | p_mediandelta_mix) +
#   plot_layout(ncol = 2, nrow = 2, widths = c(2, 2)) &
#   theme(plot.tag = element_text(face = "bold", size = 18),
#         plot.tag.position = c(0, 1))

(p_genepi_heatmap | p_deltaINT |
    p_modelin005_mix | p_mediandelta_mix) +
  plot_layout(ncol = 2, nrow = 2) &
  theme(plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0, 1))
        # axis.text = element_text(size = 11))

comparison_stats[
  Comparison == "EPI over GEN",
  .(
    MedianDelta = median(DeltaMedian),
    MaxDelta = max(DeltaMedian),
    MinDelta = min(DeltaMedian)
  ),
  by = DSM
]

comparison_stats[
  Comparison == "GEN+EPI over EPI",
  .(
    MedianDelta = median(DeltaMedian),
    MaxDelta = max(DeltaMedian),
    MinDelta = min(DeltaMedian)
  ),
  by = DSM
]


comparison_stats[
  Comparison == "GEN+EPI over GEN",
  .(
    MedianDelta = median(DeltaMedian),
    MaxDelta = max(DeltaMedian),
    MinDelta = min(DeltaMedian)
  ),
  by = DSM
]


## 5. Loading best models -----
# winner_preds_2g <- rbindlist(
#   
#   lapply(seq_len(nrow(winning_runs_2g)), function(i){
#     
#     rr <- winning_runs_2g[i]
#     
#     model_file <- file.path(path, "004_slmodels", rr$Cancer, "04_models", rr$Approach,
#                             rr$FeatureModel, "notW", rr$DSM, rr$Learner, rr$run, "model", 
#                             paste0("trained_model_", rr$DSM, ".rds"))
#     
#     pred <- extract_preds(model_file)
#     
#     pred[, `:=`(Cancer       = rr$Cancer,
#                 DSM          = rr$DSM,
#                 OmicsGroup   = rr$OmicsGroup,
#                 Approach     = rr$Approach,
#                 FeatureModel = rr$FeatureModel,
#                 Label        = rr$Label,
#                 ShortLabel   = rr$ShortLabel,
#                 Learner      = rr$Learner)]
#     
#     pred
#     }), fill = TRUE)

# 
# winner_predsHYB <- rbindlist(
#   
#   lapply(seq_len(nrow(winning_runsHYB)), function(i){
#     
#     rr <- winning_runsHYB[i]
#     
#     model_file <- file.path(path, "004_slmodels", rr$Cancer, "04_models", rr$Approach,
#                             rr$FeatureModel, "notW", rr$DSM, rr$Learner, rr$run, "model", 
#                             paste0("trained_model_", rr$DSM, ".rds"))
#     
#     pred <- extract_preds(model_file)
#     
#     pred[, `:=`(Cancer       = rr$Cancer,
#                 DSM          = rr$DSM,
#                 OmicsGroup   = rr$OmicsGroup,
#                 Approach     = rr$Approach,
#                 FeatureModel = rr$FeatureModel,
#                 Label        = rr$Label,
#                 ShortLabel   = rr$ShortLabel,
#                 Learner      = rr$Learner)]
#     
#     pred
#   }), fill = TRUE)
# 
# # names(winner_preds)
# # winner_preds[1:5]

# winner_preds_2g[, truth_num := as.integer(as.character(truth))]
# winner_predsHYB[, truth_num := as.integer(as.character(truth))]


winner_preds <- rbindlist(
  
  lapply(seq_len(nrow(winning_runs)), function(i){
    
    rr <- winning_runs[i]
    
    model_file <- file.path(path, "004_slmodels", rr$Cancer, "04_models", rr$Approach,
                            rr$FeatureModel, "notW", rr$DSM, rr$Learner, rr$run, "model", 
                            paste0("trained_model_", rr$DSM, ".rds"))
    
    pred <- extract_preds(model_file)
    
    pred[, `:=`(Cancer       = rr$Cancer,
                DSM          = rr$DSM,
                FeatureSpace   = rr$FeatureSpace,
                FeatureSpaceTx   = rr$FeatureSpaceTx,
                Approach     = rr$Approach,
                FeatureModel = rr$FeatureModel,
                Label        = rr$Label,
                ShortLabel   = rr$ShortLabel,
                Learner      = rr$Learner)]
    
    pred
  }), fill = TRUE)


winner_preds[, truth_num := as.integer(as.character(truth))]





### ... 5.1. ROC-AUC and PR-AUC curves ----

library(PRROC)
library(ggplot2)
library(patchwork)

delta_pr <- 0.005

best_epi_like <- best_parsimonious_models[
  FeatureSpace %in% c("EPI", "GEN+EPI"), {
    best_pr <- max(PR_AUC_mean)
    candidates <- .SD[PR_AUC_mean >= best_pr - delta_pr]
    candidates[which.min(TotalFeatures)]
    },
  by = .(Cancer, DSM) ]

best_gen <- best_parsimonious_models[FeatureSpace == "GEN"]

# 
# best_epi_like <- results_dt[FeatureSpace %in% c("EPI", "GEN+EPI"), {
#   best_pr <- max(PR_AUC_mean)
#   
#   candidates <- .SD[PR_AUC_mean >= best_pr - delta_pr]
#   
#   candidates[which.min(TotalFeatures)]
#   },
#   by = .(Cancer, DSM) ]
# 
# best_gen <- results_dt[FeatureSpace == "GEN", {
#   best_pr <- max(PR_AUC_mean)
#   
#   candidates <- .SD[PR_AUC_mean >= best_pr - delta_pr]
#   candidates[which.min(TotalFeatures)]
#   },
#   by = .(Cancer, DSM) ]


best_gen[, CurveGroup := "GEN"]
best_epi_like[, CurveGroup := "EPI-informed"]

best_curve_models <- rbindlist(list(best_gen, best_epi_like), fill = TRUE)


curve_preds <- merge(winner_preds, best_curve_models[, .(Cancer, DSM, FeatureModel, Learner, CurveGroup,
                                                         ShortLabel, PR_AUC_mean, ROC_AUC_mean, TotalFeatures)],
                     by = c("Cancer", "DSM", "FeatureModel", "Learner", "ShortLabel"))


roc_curve_dt <- curve_preds[, {
  roc_obj <- pROC::roc(response = truth_num, predictor = prob.1, quiet = TRUE)
  
  data.table(FPR = 1 - roc_obj$specificities,
             TPR = roc_obj$sensitivities,
             ROC_AUC = as.numeric(pROC::auc(roc_obj)))
  },
  by = .(Cancer, DSM, CurveGroup, ShortLabel) ]

roc_curve_dt[, Cancer := factor(Cancer, levels = (cancers))]


pr_curve_dt <- curve_preds[, {
  pr_obj <- PRROC::pr.curve(scores.class0 = prob.1[truth_num == 1],
                            scores.class1 = prob.1[truth_num == 0],
                            curve = TRUE)
  data.table(Recall = pr_obj$curve[,1],
             Precision = pr_obj$curve[,2],
             PR_AUC = pr_obj$auc.integral)
  },
  by = .(Cancer, DSM, CurveGroup, ShortLabel) ]

pr_curve_dt[, Cancer := factor(Cancer, levels = (cancers))]

curve_labels <- best_curve_models[, .(Cancer, DSM, CurveGroup, ShortLabel, PR_AUC_mean, ROC_AUC_mean, TotalFeatures)]
curve_labels[, PlotLabel_PR := sprintf("%s (%.2f)", ShortLabel, PR_AUC_mean)]
curve_labels[, PlotLabel_ROC := sprintf("%s (%.2f)", ShortLabel, ROC_AUC_mean)]


# winner_labels <- best_parsimonious_models[
#   ,
#   .(Cancer, DSM, OmicsGroup, FeatureModel, Label, ShortLabel, Learner, PR_AUC_mean, TotalFeatures,
#     Curve = sprintf("%s\n%s (%s)\nPR=%.3f | n=%d", OmicsGroup, ShortLabel, Learner, PR_AUC_mean, TotalFeatures))]

roc_dt2 <- merge(roc_curve_dt, curve_labels, by = c("Cancer", "DSM", "CurveGroup", "ShortLabel"))
roc_dt2[, Cancer := factor(Cancer, levels = (cancers))]
roc_dt2[, CurveGroup := factor(CurveGroup, levels = c("GEN", "EPI-informed"))]

roc_panel_info <- unique(roc_dt2[, .(Cancer, DSM, CurveGroup, ShortLabel, ROC_AUC)])
roc_panel_info[CurveGroup == "GEN", `:=`(x = 1, y = 0.23)]
roc_panel_info[CurveGroup == "EPI-informed", `:=`(x = 1, y = 0.05)]
roc_panel_info[, PlotLabel := paste0(ShortLabel, " (", sprintf("%.2f", ROC_AUC), ")")]


pr_dt2 <- merge(pr_curve_dt, curve_labels, by = c("Cancer", "DSM", "CurveGroup", "ShortLabel"))
pr_dt2[, Cancer := factor(Cancer, levels = (cancers))]
pr_dt2[, CurveGroup := factor(CurveGroup, levels = c("GEN", "EPI-informed"))]


pr_panel_info1 <- unique(pr_dt2[, .(Cancer, DSM, CurveGroup, ShortLabel, PR_AUC)])
pr_panel_info1[CurveGroup == "GEN", `:=`(x = 0, y = 0.55)]
pr_panel_info1[CurveGroup == "EPI-informed", `:=`(x = 0, y = 0.4)]
pr_panel_info1[, PlotLabel := paste0(ShortLabel, " (", sprintf("%.2f", PR_AUC), ")")]

library(grid)
library(patchwork)


# pr_panel_info23 <- unique(pr_dt2[, .(Cancer, DSM, CurveGroup, ShortLabel, PR_AUC)])
# pr_panel_info23[CurveGroup == "GEN", `:=`(x = 1, y = 0.95)]
# pr_panel_info23[CurveGroup == "EPI-informed", `:=`(x = 1, y = 0.73)]
# # pr_panel_info23[, PlotLabel := paste0(ShortLabel, " (", sprintf("%.3f", PR_AUC), ")")]
# 
# pr_panel_info23[, LabelWrap := ifelse(nchar(ShortLabel) > 19,
#                                       str_wrap(ShortLabel, width = 19),
#                                       ShortLabel)]
# pr_panel_info23[, PlotLabel := paste0(LabelWrap, " (", sprintf("%.2f", PR_AUC), ")")]



pr_panel_info2 <- unique(pr_dt2[, .(Cancer, DSM, CurveGroup, ShortLabel, PR_AUC)])
pr_panel_info2[CurveGroup == "GEN", `:=`(x = 1, y = 0.93)]
pr_panel_info2[CurveGroup == "EPI-informed", `:=`(x = 1, y = 0.76)]
pr_panel_info2[, LabelWrap := ifelse(nchar(ShortLabel) > 18,
                                      str_wrap(ShortLabel, width = 18),
                                      ShortLabel)]
pr_panel_info2[, PlotLabel := paste0(LabelWrap, " (", sprintf("%.2f", PR_AUC), ")")]


pr_panel_info3 <- unique(pr_dt2[, .(Cancer, DSM, CurveGroup, ShortLabel, PR_AUC)])
pr_panel_info3[CurveGroup == "GEN", `:=`(x = 1, y = 0.93)]
pr_panel_info3[CurveGroup == "EPI-informed", `:=`(x = 1, y = 0.73)]
pr_panel_info3[, LabelWrap := ifelse(nchar(ShortLabel) > 22,
                                      str_wrap(ShortLabel, width = 22),
                                      ShortLabel)]
pr_panel_info3[, PlotLabel := paste0(LabelWrap, " (", sprintf("%.2f", PR_AUC), ")")]




# roc_cols <- c(GEN = "#377EB8", EPI = "#E41A1C")

make_dsm_rocplot <- function(dsm_name) {
  
  ggplot(roc_dt2[DSM == dsm_name], aes(FPR, TPR, colour = CurveGroup)) +
    geom_path(linewidth = 1.1) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60") +
    geom_text(data = roc_panel_info[DSM == dsm_name], aes(x = x, y = y, label = PlotLabel, colour = CurveGroup),
              inherit.aes = FALSE, hjust = 1, size = 2.8, fontface = "bold", lineheight = 1, show.legend = FALSE) +
    facet_wrap(~ Cancer, ncol = 5) +
    scale_colour_manual(values = omicsgroup_cols) +
    # labs(x = "FPR", y = "TPR") +
    # theme_sl() +
    theme_bw(base_size = 11) +
    theme(panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.5),
          strip.background = element_rect(fill = "white", colour = "grey40"),
          strip.text = element_text(face = "bold", size = 10),
          axis.title = element_text(face = "bold", size = 12),
          axis.text = element_text(colour = "black"),
          plot.title = element_text(face = "bold", hjust = 0)
          # legend.position = "none"
    ) +
    labs(x = "1 − Specificity", y = "Sensitivity", colour = NULL) +
    theme(plot.title = element_blank())
  
}

p_rocdsm1 <- make_dsm_rocplot("DSM1")
p_rocdsm2 <- make_dsm_rocplot("DSM2")
p_rocdsm3 <- make_dsm_rocplot("DSM3")
# 
# final_rocplot <- ((p_rocdsm1 + plot_annotation(title = "DSM1")) / 
#                     (p_rocdsm2 + plot_annotation(title = "DSM2")) / 
#                     (p_rocdsm3 + plot_annotation(title = "DSM3"))) +
#   plot_layout(ncol = 1, guides = "collect") &
#   theme(legend.position = "top")


dsm1_title <- wrap_elements(textGrob("DSM1", x = 0, hjust = 0, gp = gpar(fontsize = 14, fontface = "bold")))
dsm2_title <- wrap_elements(textGrob("DSM2", x = 0, hjust = 0, gp = gpar(fontsize = 14, fontface = "bold")))
dsm3_title <- wrap_elements(textGrob("DSM3", x = 0, hjust = 0, gp = gpar(fontsize = 14, fontface = "bold")))

final_rocplot <- (dsm1_title / p_rocdsm1 / 
                    dsm2_title / p_rocdsm2 /
                    dsm3_title / p_rocdsm3) +
  plot_layout(heights = c(0.07, 1, 0.07, 1, 0.07, 1), guides = "collect") &
  theme(legend.position = "top")

final_rocplot





pr_baseline <- winner_preds[, .(Baseline = mean(truth_num)), by = .(Cancer, DSM)]
pr_baseline[, Cancer := factor(Cancer, levels = cancers)]

# pr_cols <- c(GEN = "#377EB8", EPI = "#E41A1C")

make_dsm_prplot1 <- function(dsm_name) {
  
  ggplot(pr_dt2[DSM == dsm_name], aes(Recall, Precision, colour = CurveGroup)) +
    geom_hline(data = pr_baseline[DSM == dsm_name],
               aes(yintercept = Baseline),
               colour = "grey60",
               linetype = 2,
               inherit.aes = FALSE) +
    geom_path(linewidth = 1.1) +
    # geom_abline(slope = 1, intercept = 0, linetype = 2) +
    geom_text(data = pr_panel_info1[DSM == dsm_name], aes(x = x, y = y, label = PlotLabel, colour = CurveGroup),
              inherit.aes = FALSE, hjust = 0, size = 2.8, fontface = "bold", lineheight = 0.9, show.legend = FALSE) +
    facet_wrap(~ Cancer, ncol = 5, drop = FALSE) +
    scale_colour_manual(values = omicsgroup_cols) +
    # labs(x = "FPR", y = "TPR") +
    theme_bw(base_size = 11) +
    theme(panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.5),
          strip.background = element_rect(fill = "white", colour = "grey40"),
          strip.text = element_text(face = "bold", size = 10),
          axis.title = element_text(face = "bold", size = 12),
          axis.text = element_text(colour = "black"),
          plot.title = element_text(face = "bold", hjust = 0, size = 14),
          legend.position = "none"
    ) +
    labs(title = dsm_name, x = "Recall", y = "Precision", colour = NULL)
  }


make_dsm_prplot23 <- function(dsm_name) {
  if (dsm_name == "DSM2") {
    pr_panel_info23 <- pr_panel_info2
    } else {
      pr_panel_info23 <- pr_panel_info3
      }
  
  ggplot(pr_dt2[DSM == dsm_name], aes(Recall, Precision, colour = CurveGroup)) +
    geom_hline(data = pr_baseline[DSM == dsm_name],
               aes(yintercept = Baseline),
               colour = "grey60",
               linetype = 2,
               inherit.aes = FALSE) +
    geom_path(linewidth = 1.1) +
    # geom_abline(slope = 1, intercept = 0, linetype = 2) +
    geom_text(data = pr_panel_info23[DSM == dsm_name], aes(x = x, y = y, label = PlotLabel, colour = CurveGroup),
              inherit.aes = FALSE, hjust = 1, size = 2.8, fontface = "bold", lineheight = 0.9, show.legend = FALSE) +
    facet_wrap(~ Cancer, ncol = 5) +
    scale_colour_manual(values = omicsgroup_cols) +
    # labs(x = "FPR", y = "TPR") +
    theme_bw(base_size = 11) +
    theme(panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.5),
          strip.background = element_rect(fill = "white", colour = "grey40"),
          strip.text = element_text(face = "bold", size = 10),
          axis.title = element_text(face = "bold", size = 12),
          axis.text = element_text(colour = "black"),
          plot.title = element_text(face = "bold", hjust = 0, size = 14),
          legend.position = "none"
    ) +
    labs(title = dsm_name, x = "Recall", y = "Precision", colour = NULL)
}

p_prdsm1 <- make_dsm_prplot1("DSM1")
p_prdsm2 <- make_dsm_prplot23("DSM2")
p_prdsm3 <- make_dsm_prplot23("DSM3") 

final_prplot <- (p_prdsm1 / p_prdsm2 / p_prdsm3) 

final_prplot



# 
# model_definitions <- data.table(
#   ShortLabel = c("GEN + CP",
#                  "GEN + KR",
#                  "GEN + Expr + Coexpr",
#                  "GEN + L-Paths + Expr",
#                  "GEN + S-Paths + Expr",
#                  "GEN + Expr + CP",
#                  "GEN + MUTEX-Expr",
#                  "GEN",
#                  "GEN + Expr",
#                  "GEN + Expr + KR",
#                  "GEN + L-Paths + Expr + Coexpr",
#                  
#                  "MUTEX-Ex + MUTEX 1vs1",
#                  "GEN + CRGs + Expr + Coexpr",
#                  "GEN + CRGs + Expr",
#                  "MUTEX 1vs1",
#                  "Base + ATAC",
#                  "GEN + Methyl + CRGs",
#                  "GEN-KR + CRGs + Expr + Coexpr",
#                  "GEN-KR + CRGs",
#                  "GEN-KR + MUTEX Methyl + Coexpr",
#                  "NORED",
#                  "GEN-CP + Methyl + CRGs + ATAC + Expr + Coexpr",
#                  "GEN + CRGs"),
#   
#   Omics = c("Genomic + CP",
#             "Genomic + KR",
#             "Genomic + Expression",
#             "Genomic + large pathways + Expression",
#             "Genomic + small pathways + Expression",
#             "Genomic + CP + Expression",
#             "Genomic + Expression",
#             "Genomic: SNV + CNV",
#             "Genomic + Expression",
#             "Genomic + KR + Expression",
#             "Genomic + Expression",
#             "Genomic + large pathways + Expression",
#             
#             "Genomic + Methylation + Expression + Pathways + CRGs",
#             "Genomic + CRGs + Expression",
#             "Genomic + CRGs + Expression",
#             "Genomic + Methylation + Expression",
#             "Genomic + CRGs + ATAC",
#             "Genomic + Methylation + CRGs",
#             
#             "Genomic + KR + CRGs + Expression",
#             "Genomic + KR + CRGs",
#             
#             "Genomic + KR + Methylation + Expression",
#             "Non-redundant correlation-filtered feature space",
#             "Epigenomics (methylation + CRGs + ATAC) + Expression",
#             
#             "Genomic + CP + Methylation + CRGs + ATAC + Expression",
#             "Genomic + CRGs"),
#   
#   
#   Features = c("DEA No-Methyl + MUTEX No-Methyl",
#                "DEA No-Methyl + MUTEX (No-Methyl + Expr)",
#                "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Coexpr",
#                "DEA No-Methyl + MUTEX No-Methyl + CP",
#                "DEA No-Methyl + MUTEX (No-Methyl + Expr) + CP",
#                "DEA No-Methyl + MUTEX No-Methyl + KR",
#                "DEA No-Methyl + MUTEX (No-Methyl + Expr) + KR",
#                "MUTEX (No-Methyl + Expr)",
#                "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Large PATHS",
#                "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Coexpr + Large PATHS",
#                "DEA No-Methyl + MUTEX (No-Methyl + Expr) + Small PATHS",
#                "DEA-Muts + CRGs + Coexpr + MUTEX-Muts + MUTEX-Loss + MUTEX-Gain + ATAC",
#                "MUTEX (Methyl + Expr) + DEA Methyl + CRGs + ATAC",
#                "(DEA No-Methyl + MUTEX No-Methyl + CP) + CRGs", 
#                "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX (No-Methyl + Expr) + CRGs", 
#                "(DEA No-Methyl + MUTEX No-Methyl + CP) + Expr + Coexpr + CRGs",
#                "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX Methyl + DEA Methyl + CRGs + ATAC",
#                "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX (Methyl + Expr) + DEA Methyl + CRGs + ATAC + Coexpr",
#                "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX Methyl",
#                "(DEA No-Methyl + MUTEX No-Methyl + CP) + Expr + Coexpr + MUTEX Methyl",
#                "(DEA No-Methyl + MUTEX No-Methyl + CP) + MUTEX Methyl + DEA Methyl + CRGs",
#                "(DEA No-Methyl + MUTEX No-Methyl + KR) + CRGs",
#                "(DEA No-Methyl + MUTEX No-Methyl + KR) + MUTEX (No-Methyl + Expr) + Coexpr + CRGs", 
#                "(DEA No-Methyl + MUTEX No-Methyl + KR) + Coexpr + MUTEX Methyl", 
#                "MUTEX subtype: 1-omic vs 1-omic",
#                "All DEA + All pathway + Coexpression + ATAC + CRGs + MUTEX subtype: 1-omic vs 1-omic",
#                "Non-redundant correlation-filtered feature space"))

# catalog_plot <- merge(unique(best_curve_models[, .(CurveGroup, ShortLabel, Omics, Features)]), model_definitions,
#                       by = "ShortLabel", all.x = TRUE)

catalog_plot <- unique(best_curve_models[, .(CurveGroup, ShortLabel, Omics, Features)])

catalog_plot %>%
  gt(groupname_col = "CurveGroup") %>%
  cols_hide(CurveGroup) %>%
  cols_label(ShortLabel = "Model") %>%
  # theme_gt_report(font_size = 16, row_padding = 7) %>%
  tab_style(style = list(cell_fill(color = "#5B7BE3"),
                         cell_text(color = "white", weight = "bold")),
            locations = cells_row_groups(groups = "GEN")) %>%
  tab_style(style = list(cell_fill(color = "#D97706"),
                         cell_text(color = "white", weight = "bold")),
            locations = cells_row_groups(groups = "EPI-informed")) %>%
  cols_width(ShortLabel ~ px(230),
             Omics      ~ px(400),
             Features   ~ px(370)) %>%
  tab_footnote(
    footnote = "CP: Canonical pathways; KR: KEGG and Reactome pathways; CRGs: Chromatin Regulatory Genes; ATAC: chromatin accessibility features.",
    locations = cells_title(groups = "title")
  )




# 
# 
# fold_prauc <- curve_preds[, {
#   pr_obj <- PRROC::pr.curve(scores.class0 = prob.1[truth_num == 1],
#                             scores.class1 = prob.1[truth_num == 0],
#                             curve = FALSE)
#   .(PR_AUC = pr_obj$auc.integral)
#   
#   }, by = .(Cancer, DSM, Fold, CurveGroup)]
# 
# fold_prauc_wide <- dcast(fold_prauc,
#                          Cancer + DSM + Fold ~ CurveGroup,
#                          value.var = "PR_AUC")
# 
# heat_stats <- fold_prauc_wide[,
#                               .(DeltaPR = mean(`EPI-informed` - GEN),
#                                 p = wilcox.test(`EPI-informed`, GEN, paired = TRUE)$p.value),
#                               by = .(Cancer, DSM)]
# 
# heat_stats[, p.adj := p.adjust(p, method = "BH")]
# heat_stats[, Sig :=
#              fifelse(p.adj < 0.001, "***",
#                      fifelse(p.adj < 0.01,  "**",
#                              fifelse(p.adj < 0.05,  "*", "")))]
# 
# heat_stats[, Label := paste0(sprintf("%.3f", DeltaPR), Sig)]



heat_gain <- dcast(best_curve_models[, .(Cancer, DSM, CurveGroup, PR_AUC_mean)],
                   Cancer + DSM ~ CurveGroup,
                   value.var = "PR_AUC_mean")

heat_gain[, DeltaPR := `EPI-informed` - GEN]
# heat_gain[, Cancer := factor(Cancer, levels = rev(cancer_order))]

# 
# ggplot(heat_gain, aes(DSM, Cancer, fill = DeltaPR)) +
#   geom_tile() +
#   geom_text(aes(label = sprintf("%.3f", DeltaPR))) +
#   scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0)


# order cancers by average gain
cancer_order_curve <- heat_gain[,
                                .(Gain = mean(DeltaPR)),
                                by = Cancer][order(-Gain), Cancer]

heat_gain[, Cancer := factor(Cancer, levels = rev(cancer_order_curve))]

p_heatgain <- ggplot(heat_gain, aes(DSM, Cancer, fill = DeltaPR)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.3f", DeltaPR)), size = 4) +
  # scale_fill_viridis_c(option = "magma", name = expression(Delta*" PR-AUC")) +
  scale_fill_gradientn(colours = c("#FFF7EC", "#FDD49E", "#FDB863", "#D97706"),
                       name = "EPI-informed gain\n(Δ PR-AUC)") +
  labs(x = NULL, y = "Cancer") +
  theme_sl() +
  theme(legend.position = "right")


# winner_map <- best_curve_models[CurveGroup == "EPI-informed", .(Cancer, DSM, ShortLabel, FeatureSpaceTx)]

winner_map <- copy(best_curve_models)
winner_map[, Cancer := factor(Cancer, levels = rev(cancer_order_curve))]

winner_map[, ModelFamily :=
             fifelse(ShortLabel == "NORED", "NORED",
                     fifelse(grepl("MUTEX 1vs1|MUTEX-M|Methyl", ShortLabel), "Methylation",
                             fifelse(grepl("CRGs|ATAC|EPI", ShortLabel), "CRG-based",
                                     fifelse(grepl("Tx|Expr", ShortLabel), "Expression",
                                             fifelse(grepl("CP|KR|PATH", ShortLabel), "Pathway-based",
                                                     "Genomic")))))]

winner_map[, ModelFamily := factor(ModelFamily, levels = c("Genomic", "Expression", "Pathway-based",
                                                           "CRG-based", "Methylation", "NORED"))]

winner_map[, Label := str_wrap(ShortLabel, width = 14)]
winner_map[, Label_long := paste0(Label, "\n", Learner, " (", TotalFeatures, ")")]
winner_map[, LabelL := str_wrap(ShortLabel, width = 22)]
winner_map[, Label_longL := paste0(LabelL, "\n (", TotalFeatures, ")")]
# winner_map[, Label_long2 := str_wrap(Label_long, width = 14)]

# winner_map[, txt_col := ifelse(ModelFamily %in% c("CRG-based", "Methylation", "NORED"), "white", "black")]

# family_cols <- c(
#   "Genomic"       = "#8CB9E8",  # soft blue
#   "Expression"    = "#A8D5A2",  # soft green
#   "Pathway-based" = "#E7D79A",  # warm sand
#   "CRG-based"     = "#7FC7D8",  # stronger teal
#   "Methylation"   = "#CDB7E9",  # lavender
#   "NORED"         = "#E5A6C8"   # dusty rose
# )

family_cols_light <- c(
    "Genomic"       = "#EEF4FC",
    "Expression"    = "#EEF7EC",
    "Pathway-based" = "#FBF6E8",
    "CRG-based"     = "#EAF7FB",
    "Methylation"   = "#F4EDFB",
    "NORED"         = "#FCEEF6"
  )

family_cols <- c("Genomic"       = "#9CBFE6",
                 "Expression"    = "#B4D9AE",
                 "Pathway-based" = "#E8DBB1",
                 "CRG-based"     = "#6FBFD3",
                 "Methylation"   = "#BFA4E3",
                 "NORED"         = "#D98AB7")

# family_cols <- c(
#   "Genomic"       = "#7FA4D8",
#   "Expression"    = "#8FC78C",
#   "Pathway-based" = "#D4BD72",
#   "CRG-based"     = "#4FAFC7",
#   "Methylation"   = "#A98AD8",
#   "NORED"         = "#D67BB3"
# )


# p_bestomics <- ggplot(winner_map, aes(CurveGroup, Cancer, fill = ModelFamily)) +
#   geom_tile() +
#   geom_text(aes(label = Label), size = 4) +
#   facet_wrap(DSM ~ .) +
#   scale_fill_manual(values = family_cols, name = "Selected feature family") +
#   scale_colour_identity() +
#   labs(x = NULL) +
#   theme_sl()

# p_bestomics <- ggplot(winner_map, aes(CurveGroup, Cancer, fill = ModelFamily)) +
#   geom_tile(fill = "white", aes(colour = ModelFamily), linewidth = 2) +
#   geom_text(aes(label = Label), size = 4) +
#   facet_wrap(DSM ~ .) +
#   scale_colour_manual(values = family_cols, name = "Selected feature family") +
#   labs(x = NULL) +
#   theme_sl()

learner_light_cols <- c(
  EN  = "#D2C1B7",
  RF  = "#C3E3E0",
  XGB = "#E9C6DA"
)

p_bestomics <- ggplot(winner_map, aes(CurveGroup, Cancer, fill = ModelFamily)) +
  geom_tile(aes(fill = ModelFamily, colour = ModelFamily), linewidth = 2) +
  geom_text(aes(label = Label), size = 4) +
  facet_wrap(DSM ~ .) +
  scale_fill_manual(values = family_cols_light, name = "Selected feature family") +
  scale_colour_manual(values = family_cols, name = "Selected feature family") +
  labs(x = NULL) +
  theme_sl()


p_bestomics_learner <- ggplot(winner_map, aes(CurveGroup, Cancer, fill = Learner)) +
  geom_tile(aes(fill = Learner, colour = Learner), linewidth = 2) +
  # geom_tile() +
  geom_text(aes(label = Label_longL), size = 4) +
  facet_wrap(DSM ~ .) +
  scale_fill_manual(values = learner_light_cols, name = "Algorithm") +
  scale_colour_manual(values = learner_cols, name = "Algorithm") +
  # scale_colour_identity() +
  labs(x = NULL) +
  theme_sl()


p_dsmimprove <- ggplot(heat_gain, aes(DSM, DeltaPR, fill = DSM)) +
  geom_violin(alpha = 0.6, color = NA) +
  geom_boxplot(width = 0.12, alpha = 0.8, outlier.shape = NA) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_jitter(width = 0.08, size = 2, alpha = 0.7) +
  # geom_point(position = position_jitter(width = 0.05), size = 2) +
  scale_fill_manual(values = dsm_cols) +
  labs(y = "Δ PR-AUC", x = NULL) +
  theme_sl() +
  theme(legend.position = "none")


((p_heatgain / p_dsmimprove) | p_bestomics) +
  plot_layout(widths = c(1, 1.6)) +
  plot_annotation(tag_levels = "A")  &
  theme(plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0, 1))


heat_gain[
  ,
  .(
    MedianGain = median(DeltaPR),
    MaxGain = max(DeltaPR),
    MinGain = min(DeltaPR)
  ),
  by = DSM
]

best_curve_models[
  ,
  .(
    MedianPR = median(PR_AUC_mean)
  ),
  by = .(CurveGroup, DSM)
]

heat_gain[order(-DeltaPR)]
heat_gain[, .(MeanGain = mean(DeltaPR)), by = Cancer][order(-MeanGain)]

# 
# cancer_summary_gains <- heat_gain[,
#                                   .(MedianGain = median(DeltaPR)),
#                                   by = Cancer][order(-MedianGain)]
# 
# 
# p_D <- ggplot(cancer_summary_gains, aes(reorder(Cancer, MedianGain), MedianGain)) +
#   geom_col(fill = "#7E57C2") +
#   coord_flip() +
#   labs(y = expression("Median "*Delta*" PR-AUC"),
#        x = NULL) +
#   theme_sl()











### ... 5.2. IMPORTANCE ----
stad_dsm3_epi <- readRDS("/mnt/CCBdata/projects/SynthLeth/004_slmodels/STAD/04_models/EPIVALUE/GEN_expr_CRGS/notW/DSM3/EN/job1165226_20261029_073317/model/trained_model_DSM3.rds")
stad_dsm3_gen <- readRDS("/mnt/CCBdata/projects/SynthLeth/004_slmodels/STAD/04_models/EPIGEN/GEN_no_metexpr/notW/DSM3/EN/job1050268_20260903_230350/model/trained_model_DSM3.rds")


extract_en_importance <- function(model){
  
  beta <- as.matrix(model$beta)
  
  imp <- data.table(feature = rownames(beta),
                    importance = rowMeans(abs(beta)) * rowSums(beta != 0) / ncol(beta))
  
  imp[importance > 0]
  }

extract_model_importance <- function(res){
  
  imp_raw <- rbindlist(
    lapply(names(res$tuned_models), function(cv){
      
      mod <- res$tuned_models[[cv]]$learner$model
      
      imp <- extract_en_importance(mod)
      
      # imp[, importance := importance / max(importance)]
      
      imp[, CV := cv]
      
      imp
    }),
    fill = TRUE
  )
  
  imp_raw[,
          .(mean_importance = mean(importance),
            sd_importance   = sd(importance),
            n_CV            = .N,
            freq_CV         = .N / length(unique(imp_raw$CV))),
          by = feature]
  }


stad_dsm3_epi_imp <- extract_model_importance(stad_dsm3_epi)
stad_dsm3_gen_imp <- extract_model_importance(stad_dsm3_gen)

meta_epi <- winning_runs[Cancer == "STAD" & DSM == "DSM3" & Learner == "EN" & FeatureModel == "GEN_expr_cp_CRGS"][1]
meta_gen <- winning_runs[Cancer == "STAD" & DSM == "DSM3" & Learner == "EN" & FeatureModel == "GEN_no_metexpr"][1]

stad_dsm3_epi_imp[, `:=`(Cancer        = meta_epi$Cancer,
                         DSM           = meta_epi$DSM,
                         FeatureSpace  = meta_epi$FeatureSpace,
                         FeatureSpaceTx= meta_epi$FeatureSpaceTx,
                         Approach      = meta_epi$Approach,
                         FeatureModel  = meta_epi$FeatureModel,
                         Label         = meta_epi$Label,
                         ShortLabel    = meta_epi$ShortLabel,
                         Learner       = meta_epi$Learner)]

stad_dsm3_gen_imp[, `:=`(Cancer        = meta_gen$Cancer,
                         DSM           = meta_gen$DSM,
                         FeatureSpace  = meta_gen$FeatureSpace,
                         FeatureSpaceTx= meta_gen$FeatureSpaceTx,
                         Approach      = meta_gen$Approach,
                         FeatureModel  = meta_gen$FeatureModel,
                         Label         = meta_gen$Label,
                         ShortLabel    = meta_gen$ShortLabel,
                         Learner       = meta_gen$Learner)]



extract_importance <- function(importance_file){
  
  imp <- readRDS(importance_file)
  
  as.data.table(imp)
  
}

# best_curve_models

winner_importance <- rbindlist(
  
  lapply(seq_len(nrow(best_curve_models)), function(i){ ## winning_runs
    
    rr <- best_curve_models[i]
    
    imp_file <- file.path(path, "004_slmodels", rr$Cancer, "04_models", rr$Approach, rr$FeatureModel, "notW",
                          rr$DSM, rr$Learner, rr$run, "importance", paste0("summary_", rr$DSM, ".rds"))
    
    imp <- extract_importance(imp_file)
    
    imp[, `:=`(Cancer       = rr$Cancer,
               DSM          = rr$DSM,
               FeatureSpace = rr$FeatureSpace,
               FeatureSpaceTx = rr$FeatureSpaceTx,
               Approach     = rr$Approach,
               FeatureModel = rr$FeatureModel,
               Label        = rr$Label,
               ShortLabel   = rr$ShortLabel,
               Learner      = rr$Learner)]
    imp
    }),
  fill = TRUE )

winner_importance <- winner_importance[!(Cancer == "STAD" & DSM == "DSM3" & Learner == "EN")]
winner_importance <- rbindlist(list(winner_importance, stad_dsm3_epi_imp, stad_dsm3_gen_imp), fill = TRUE)

# names(winner_importance)

winner_importance[order(-mean_importance), head(.SD, 10), by = .(Cancer, DSM, ShortLabel)]
# winner_importance[1:10]

# winner_importance[,
#                   RelImp := mean_importance / max(mean_importance),
#                   by = .(Cancer, DSM, ShortLabel)]


winner_importance[,
                  RelImp := {
                    mx <- max(mean_importance, na.rm = TRUE)
                    mean_importance / ifelse(mx == 0, 1, mx)
                    },
                  by = .(Cancer, DSM, ShortLabel, Learner)]


winner_importance[,
                  Rank := frank(-mean_importance, ties.method = "first"),
                  by = .(Cancer, DSM, ShortLabel)]

winner_importance[,
                  FeatureClass := fifelse(grepl("Met|Methyl|met|ATAC|crgs", feature), "EPI", "GEN")]


# winner_importance[,
#                   FeatureClass2 := fifelse(grepl("Met|Methyl|met|ATAC|crgs", feature), "EPI",
#                                            fifelse(grepl("correlexpr|over|under|ATAC|crgs", feature), "Tx",
#                                                    "GEN"))]

winner_importance[, FeatureClassTx := fcase(
  grepl("ATAC|Met|Methyl|met|crgs", feature, ignore.case = TRUE), "EPI",
  grepl("correlexpr|over|under", feature, ignore.case = TRUE), "Tx",
  default = "GEN")]


imp_curve <- merge(winner_importance,
                   best_curve_models[, .(Cancer, DSM, FeatureModel, Learner, CurveGroup)],
                   by = c("Cancer", "DSM","FeatureModel", "Learner"))

imp_curve[, unique(CurveGroup), by = .(Cancer, DSM)]
imp_curve[, uniqueN(CurveGroup), by = .(Cancer, DSM)]

imp_curve_model <- imp_curve[,
                             .(Importance = sum(RelImp)),
                             by = .(Cancer, DSM, CurveGroup, ShortLabel, FeatureClassTx)]


imp_curve_model[,
                PctImp := Importance / sum(Importance),
                by = .(Cancer, DSM, CurveGroup, ShortLabel)]

# missing_imp <- data.table(Cancer = "STAD",
#                           DSM = "DSM3",
#                           CurveGroup = c("GEN", "EPI-informed"),
#                           x = c(1, 2),
#                           y = 0.5,
#                           label = "EN\n(no data)")

imp_curve_model[, Cancer := factor(Cancer, levels = cancers)]
# missing_imp[, Cancer := factor(Cancer, levels = cancers)]

# p_bestfeatclass <- ggplot(imp_curve_model, aes(CurveGroup, PctImp, fill = FeatureClassTx)) +
#   geom_col(position = "fill") +
#   # geom_text(data = missing_imp, aes(x = CurveGroup, y = y, label = label),
#   #           inherit.aes = FALSE, colour = "black", size = 3) +
#   facet_grid(DSM ~ Cancer) +
#   scale_fill_manual(values = c(GEN = "#5B7BE3", Tx  = "#2CA25F", EPI = "#F28E2B")) +
#   scale_y_continuous(labels = scales::percent) +
#   labs(x = NULL, y = "% relative importance", fill = "Feature class") +
#   theme_sl()


# 
# imp_heat <- imp_curve_model[,
#                             .(PctImp = sum(PctImp)),
#                             by = .(Cancer, DSM, CurveGroup, FeatureClassTx) ]
# 
# 
# ggplot(imp_heat, aes(FeatureClassTx, Cancer, fill = PctImp)) +
#   geom_tile() +
#   facet_grid(DSM ~ CurveGroup) +
#   geom_text(aes(label = scales::percent(PctImp, accuracy = 1)))



imp_summary <- imp_curve_model[,
                               .(PctImp = mean(PctImp)),
                               by = .(DSM, CurveGroup, FeatureClassTx)]


# p_bestfeatclass <- ggplot(imp_summary, aes(CurveGroup, PctImp, fill = FeatureClassTx)) +
#   geom_col(position = "fill") +
#   facet_wrap(~DSM) +
#   scale_fill_manual(values = c(GEN = "#5B7BE3", Tx  = "#2CA25F", EPI = "#F28E2B")) +
#   scale_y_continuous(labels = scales::percent) +
#   labs(x = NULL, y = "% relative importance", fill = "Feature class") +
#   theme_sl()

p_bestfeatclass <- ggplot(imp_summary, aes(CurveGroup, PctImp, fill = FeatureClassTx)) +
  geom_col(position = "fill", width = 0.85) +
  facet_wrap(~DSM, nrow = 1) +
  scale_fill_manual(values = c(GEN = "#5B7BE3", Tx  = "#2CA25F", EPI = "#F28E2B")) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Feature importance (%)", fill = "Feature class") +
  theme_sl()

imp_epi_summary <- imp_curve_model[CurveGroup == "EPI-informed",
                                   .(PctImp = mean(PctImp)),
                                   by = .(DSM, FeatureClassTx)]

p_classimp <- ggplot(imp_epi_summary, aes(DSM, FeatureClassTx, fill = PctImp)) +
  geom_tile() +
  scale_fill_gradientn(colours = c("#FDD49E", "#FDB863", "#D97706")) +
  labs(x = NULL, y = "Feature class", fill = "Importance") +
  theme_sl() +
  theme(legend.position = "right") 

# 
# feature_score <- imp_curve[Rank <= 20, .(TotalImp = sum(RelImp)), by = .(DSM, feature, FeatureClassTx)] # [order(-TotalImp)]
# # feature_score[, TotalImpScaled := TotalImp / max(TotalImp)]
# # feature_score[, Cancer := factor(Cancer, levels = cancers)]
# 
# top_features <- feature_score[order(-TotalImp), head(.SD, 20), by = DSM]
# 
# p_imp <- ggplot(top_features, aes(reorder(feature, TotalImp), TotalImp, fill = FeatureClassTx)) +
#   geom_col() +
#   coord_flip() +
#   facet_wrap(~ DSM, scales = "free_y") +
#   scale_fill_manual(values = c(GEN = "#5B7BE3", Tx = "#2CA25F", EPI = "#D97706")) +
#   labs(x = NULL, y = "Cumulative relative importance", fill = "Feature class") +
#   theme_sl()
# 
# 
# # ggplot(feature_score[1:30], aes(reorder(feature, TotalImpScaled), TotalImpScaled, fill = FeatureClassTx)) +
# #   geom_col() +
# #   coord_flip() +
# #   scale_fill_manual(values = omicsgroup_cols) +
# #   labs(x = "DSM", y = "Relative importance", fill = "Feature class") +
# #   theme_sl()
# 
# feature_freq_dsm <- imp_curve[Rank <= 20, .N, by = .(DSM, feature, FeatureClassTx)]
# top_freq_dsm <- feature_freq_dsm[order(-N), head(.SD, 20), by = DSM]
# 
# p_freq <- ggplot(top_freq_dsm, aes(reorder(feature, N), N, fill = FeatureClassTx)) +
#   geom_col() +
#   coord_flip() +
#   facet_wrap(~ DSM, scales = "free_y") +
#   scale_fill_manual(values = c(GEN = "#5B7BE3", Tx = "#2CA25F", EPI = "#D97706")) +
#   labs(x = NULL, y = "Frequency among top-20 features", fill = "Feature class") +
#   theme_sl()
# 
# 
# feature_freq <- imp_curve[
#   Rank <= 20,
#   .N,
#   by = .(feature, FeatureClassTx)
# ][order(-N)]
# 
# top_features <- feature_freq[1:20]
# 
# p_freq <- ggplot(
#   top_features,
#   aes(
#     reorder(feature, N),
#     N,
#     fill = FeatureClassTx
#   )
# ) +
#   geom_col() +
#   coord_flip() +
#   scale_fill_manual(values = c(GEN = "#5B7BE3", Tx  = "#2CA25F", EPI = "#D97706")) +
#   theme_sl()  +
#   labs(x = NULL, y = "Frequency among top-20 features", fill = "Feature class") +
#   theme_sl()
# 
# 
# (p_bestfeatclass / (p_imp | p_freq)) +
#   plot_layout(guides = "collect") &
#   theme(legend.position = "top")





best_labels <- c(
  "gain_VS_gain" = "MUTEX: Gain-Gain",
  "gain_VS_met" = "MUTEX: Gain-Met",  
  "over_VS_met" = "MUTEX: Over-Met",  
  "loss_VS_met" = "MUTEX: Loss-Met",  
  "over_VS_gain" = "MUTEX: Over-Gain",  
  "under_VS_gain" = "MUTEX: Under-Gain",  
  "gain_VS_under" = "MUTEX: Gain-Under",  
  "under_VS_met" = "MUTEX: Under-Met",  
  "loss_VS_gain" = "MUTEX: Loss-Gain",
  "loss_VS_loss" = "MUTEX: Loss-Loss",  
  "under_VS_under" = "MUTEX: Under-Under",
  "snv_VS_snv" = "MUTEX: Mut-Mut", 
  "ATACseqPANCAN" = "ATAC: PanCan", 
  "loss_VS_under" = "MUTEX: Loss-Under",  
  "met_VS_gain" = "MUTEX: Met-Gain",  
  "snv_VS_gain" = "MUTEX: Mut-Gain",  
  "over_VS_over" = "MUTEX: Over-Over",
  "gain_over_VS_gain" = "MUTEX: Gain+Over-Gain",  
  "under_VS_loss" = "MUTEX: Under-Loss",
  "over_VS_under" = "MUTEX: Over-Under",
  "under_VS_over" = "MUTEX: Under-Over",
  "gain_VS_gain_over" = "MUTEX: Gain-Gain+Over",
  "gain_over_VS_gain_over" = "MUTEX: Gain+Over-Gain+Over")

imp_feat_cols <- c(GEN = "#5B7BE3", Tx  = "#2CA25F", EPI = "#F28E2B")

imp_curve_epi <- imp_curve[CurveGroup == "EPI-informed"]
imp_curve_epi[,
              Weight := RelImp / sum(RelImp),
              by = .(Cancer, DSM, ShortLabel)]

feature_score_epi <- imp_curve_epi[Rank <= 10,
                                   .(TotalImp = sum(Weight)),
                                   by = .(DSM, feature, FeatureClassTx)]

top_imp_epi <- feature_score_epi[order(-TotalImp), head(.SD, 10), by = DSM]
top_imp_epi[, Rank := frank(-TotalImp, ties.method = "first"), by = DSM]
top_imp_epi[, feature_label := fcoalesce(best_labels[feature], feature)]
# top_imp_epi[, feature_ord := reorder_within(feature_label, TotalImp, DSM)]
top_imp_epi[, label_col := ifelse(TotalImp > 0.4, "white", "black")]
top_imp_epi[, feature_label := factor(feature_label, levels = rev(unique(feature_label)))]

feature_order <- top_imp_epi[,
                             .(Overall = max(TotalImp)),
                             by = feature_label][order(Overall)]$feature_label

top_imp_epi[, feature_label := factor(feature_label, levels = feature_order)]
# top_imp_epi[, feature_label_col := paste0("<span style='color:", imp_feat_cols[FeatureClassTx], "'>", feature_label, "</span>")]
top_imp_epi[, feature_label_col := paste0("<span style='color:", imp_feat_cols[FeatureClassTx], "'>■</span> ", feature_label)]

# rng <- range(top_imp_epi$TotalImp, na.rm = TRUE)
# mid <- mean(rng)
# 
# top_imp_epi[, label_col := ifelse(TotalImp < mid, "white", "black")]

# ggplot(top_imp_epi, aes(feature_ord, TotalImp, fill = FeatureClassTx)) +
#   geom_col() +
#   coord_flip() +
#   facet_wrap(~ DSM, scales = "free_y") +
#   scale_y_reordered() +
#   scale_fill_manual(values = c( GEN = "#5B7BE3", Tx  = "#2CA25F", EPI = "#D97706")) +
#   labs(
#     x = NULL,
#     y = "Cumulative relative importance",
#     fill = "Feature class"
#   ) +
#   theme_sl()

# top_imp_epi[, Cancer := factor(Cancer, levels = cancers)]

# p_imp_epi <- ggplot(top_imp_epi, aes(feature_ord, TotalImp, fill = FeatureClassTx)) +
#   geom_col() +
#   coord_flip() +
#   facet_wrap(~ DSM, scales = "free_y") +
#   scale_x_reordered() +
#   scale_fill_manual(values = c(GEN = "#5B7BE3", Tx  = "#2CA25F", EPI = "#F28E2B")) +
#   labs(x = NULL, y = "Cumulative relative importance", fill = "Feature class") +
#   theme_sl()

# 
# ann_imp <- unique(top_imp_epi[, .(feature_label, FeatureClassTx)])
# ann_imp[, x := 0]
# 
# p_imp_ann <- ggplot(ann_imp, aes(x, feature_label, fill = FeatureClassTx)) +
#   geom_tile() +
#   scale_fill_manual(values = c(GEN = "#5B7BE3", Tx  = "#2CA25F", EPI = "#F28E2B")) +
#   theme_void() +
#   labs(y = "Top predictive features") +
#   theme(legend.position = "none",
#         axis.title.y = element_text(angle = 90, face = "bold", margin = margin(r = 15)))


# imp_labs <- unique(top_imp_epi[, .(feature_label, feature_label_col)])
# imp_labs <- setNames(imp_labs$feature_label_col, imp_labs$feature_label)


p_imp_epi <- ggplot(top_imp_epi, aes(DSM, feature_label, fill = TotalImp)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.1f", TotalImp), colour = label_col), size = 4) +
  scale_colour_identity() +
  scale_fill_gradientn(colours = c("#FDD49E", "#FDB863", "#D97706")) +
  # scale_fill_viridis_c(option = "magma", begin = 0.15, end = 0.9, name = "Cumulative\nimportance") +
  scale_y_discrete(labels = setNames(top_imp_epi$feature_label_col, top_imp_epi$feature_label)) +
  labs(x = NULL, y = "Feature", fill = "Cumulative\nimportance") +
  theme_sl() +
  theme(legend.position = "right",
        axis.text.y = ggtext::element_markdown())

# feature_levels <- levels(top_imp_epi$feature_label)
# ann_imp[, feature_label := factor(feature_label, levels = feature_levels)]
# top_imp_epi[, feature_label := factor(feature_label, levels = feature_levels)]

# (p_imp_ann | p_imp_epi) +
#   plot_layout(guides = "collect", widths = c(0.02, 1))


feature_freq_epi <- imp_curve_epi[Rank <= 20,
                                  .N,
                                  by = .(DSM, feature, FeatureClassTx)] #[order(-N)]

top_freq_epi <- feature_freq_epi[order(-N), head(.SD, 10), by = DSM]
top_freq_epi[, feature_label := fcoalesce(best_labels[feature], feature)]
# top_freq_epi[, feature_label_col := paste0("<span style='color:", imp_feat_cols[FeatureClassTx], "'>", feature_label, "</span>")]
top_freq_epi[, feature_label_col := paste0("<span style='color:", imp_feat_cols[FeatureClassTx], "'>■</span> ", feature_label)]

feature_order_freq <- top_freq_epi[,
                                   .(Overall = max(N, na.rm = TRUE)),
                                   by = feature_label][order(Overall)]$feature_label

top_freq_epi[, feature_label := factor(feature_label, levels = feature_order_freq)]
top_freq_epi[, label_col := ifelse(N > 7, "white", "black")]

# 
# 
# ann_freq <- unique(top_freq_epi[, .(feature_label, FeatureClassTx)])
# ann_freq[, x := 0]
# 
# p_freq_ann <- ggplot(ann_freq, aes(x, feature_label, fill = FeatureClassTx)) +
#   geom_tile() +
#   scale_fill_manual(values = c(GEN = "#5B7BE3", Tx  = "#2CA25F", EPI = "#F28E2B")) +
#   theme_void() +
#   labs(y = "Most recurrent features") +
#   theme(legend.position = "none",
#         axis.title.y = element_text(angle = 90, face = "bold", margin = margin(r = 15)))
# 

p_freq_epi <- ggplot(top_freq_epi, aes(DSM, feature_label, fill = N)) +
  geom_tile(color = "white") +
  # geom_text(aes(label = N), size = 4) +
  geom_text(aes(label = N, colour = label_col), size = 4) +
  scale_fill_gradientn(colours = c("#FEF6E8", "#F7C97F", "#EEA33E", "#B85C00")) +
  scale_colour_identity() +
  scale_y_discrete(labels = setNames(top_freq_epi$feature_label_col, top_freq_epi$feature_label)) +
  labs(x = NULL, y = "Feature", fill = "Feature\nfrequency") +
  theme_sl() +
  theme(legend.position = "right",
        axis.text.y = ggtext::element_markdown())
# 
# feature_levels_freq <- unique(top_freq_epi$feature_label)
# ann_freq[, feature_label := factor(feature_label, levels = rev(feature_levels_freq))]
# top_freq_epi[, feature_label := factor(feature_label, levels = rev(feature_levels_freq))]

# p_annimp <- (p_imp_ann | p_imp_epi) + plot_layout(widths = c(0.02, 1))
# p_annfreq <- (p_freq_ann | p_freq_epi) + plot_layout(widths = c(0.02, 1))

# bottom_row <- wrap_elements(p_annimp) | wrap_elements(p_annfreq)

# (((p_bestfeatclass | p_classimp) + plot_layout(widths = c(1, 0.5))) / (p_imp_epi | p_freq_epi)) +
#   plot_layout(heights = c(1, 1.6)) 



### epigenomic gain driven by ####
epi_layers <- data.table(Baseline = c("GEN_nomet", "GEN_nomet", "GEN_nomet", "GEN_nomet", "GEN_nomet"),
                         Model = c("GEN_nomet_DEAmet", "GEN_nomet_MUTEXmet", "GEN_met", "GEN_nomet_CRGS", "GEN_nomet_ATAC"),
                         Layer = c("DEA-Methyl", "MUTEX-Methyl", "Methylation DEA + MUTEX", "CRGs", "ATAC"))


baseline_dt <- summary_dt_noweights[FeatureModel %in% unique(epi_layers$Baseline),
                                    .(Cancer, DSM, Learner, Baseline = FeatureModel, BasePR = PR_AUC_mean)]


epi_dt <- merge(summary_dt_noweights[FeatureModel %in% epi_layers$Model], epi_layers,
                by.x = "FeatureModel", by.y = "Model")


epi_gain <- merge(epi_dt, baseline_dt, by = c("Cancer", "DSM", "Learner", "Baseline"))

epi_gain[, DeltaPR := PR_AUC_mean - BasePR]


epi_gain_summary <- epi_gain[,
                             .(MeanDelta = mean(DeltaPR),
                               MedianDelta = median(DeltaPR),
                               SDDelta = sd(DeltaPR)),
                             by = .(DSM, Layer)]

epi_gain_summary

learner_cols <- c(
  EN  = "#9C755F",
  RF  = "#76B7B2",
  XGB = "#CC79A7"
)



ggplot(
  epi_gain,
  aes(
    Layer,
    DeltaPR,
    colour = Learner,
    group = Learner
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  stat_summary(
    fun = median,
    geom = "line",
    linewidth = 1
  ) +
  stat_summary(
    fun = median,
    geom = "point",
    size = 3
  ) +
  facet_wrap(~DSM) +
  scale_colour_manual(values = learner_cols) +
  theme_sl() +
  labs(
    y = expression(Delta*" PR-AUC"),
    x = NULL,
    colour = "Algorithm"
  )


# family_cols2 <- c(
#   "ATAC"                 = ATACfeat,
#   "CRGs"                 = "#6FBFD3",
#   "DEA-Methyl"           = DEA,
#   "MUTEX-Methyl"         = "#957CC7",
#   "Combined\nMethylation"= "#5A189A"
# )

family_cols2 <- c("ATAC"       = "#C65D3B",
                  "DEA-Methyl"    = "#B34773",
                  "MUTEX-Methyl" = "#957CC7",
                  "CRGs"     = "#6FBFD3",
                  "Methylation DEA + MUTEX"   = "#5A189A")


epi_gain_summary2 <- epi_gain[
  ,
  .(
    MeanDelta = mean(DeltaPR),
    SDDelta = sd(DeltaPR)
  ),
  by = .(
    DSM,
    Layer
  )
]


epi_gain_summary2[
  ,
  Layer := factor(
    Layer,
    levels = c(
      "ATAC",
      "CRGs",
      "DEA-Methyl",
      "MUTEX-Methyl",
      "Methylation DEA + MUTEX"
    )
  )
]

epi_gain_summary2[
  Layer == "Methylation DEA + MUTEX",
  LayerLegend := "DEA + MUTEX Methyl"
]

epi_gain_summary2[
  Layer == "Methylation DEA + MUTEX",
  LayerPlot := "Methyl\nDEA+MUTEX"
]

epi_gain_summary2[
  Layer != "Methylation DEA + MUTEX",
  LayerPlot := Layer
]


epi_gain_summary2[
  ,
  LayerPlot := factor(
    LayerPlot,
    levels = c(
      "ATAC",
      "DEA-Methyl",
      "CRGs",
      "MUTEX-Methyl",
      "Methyl\nDEA+MUTEX"
    )
  )
]


p_epigain <- ggplot(
  epi_gain_summary2,
  aes(
    LayerPlot,
    MeanDelta,
    fill = Layer
  )
) +
  geom_col() +
  geom_errorbar(
    aes(
      ymin = MeanDelta - SDDelta,
      ymax = MeanDelta + SDDelta
    ),
    width = 0.2
  ) +
  scale_colour_identity() +
  # coord_flip() +
  facet_wrap(~DSM) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  scale_fill_manual(values = family_cols2) +
  theme_sl() +
  labs(
    y = ("Δ PR-AUC"),
    x = NULL) +
  labs(tag = "D") +
  theme(plot.tag = element_text(size = 16, face = "bold", family = "sans"))


  
  
library(rstatix)

epi_gain[Layer == "Methylation DEA + MUTEX",
         LayerPlot := "Methyl\nDEA+MUTEX"]

epi_gain[Layer != "Methylation DEA + MUTEX",
         LayerPlot := Layer]


epi_stats <- epi_gain[,
                      .(DeltaPR),
                      by = .(DSM, LayerPlot)] %>%
  group_by(DSM) %>%
  pairwise_wilcox_test(DeltaPR ~ LayerPlot, p.adjust.method = "BH")

setDT(epi_stats)
epi_stats_sig <- epi_stats[p.adj < 0.05]
epi_stats_sig

epi_stats_sig <- as.data.table(epi_stats_sig)
  
epi_stats_sig[,
              y.position := max(epi_gain_summary2$MeanDelta, na.rm = TRUE) +
                seq(0.005, by = 0.005, length.out = .N),
              by = DSM]

library(ggpubr)
  
p_epigain2 <- p_epigain +
  stat_pvalue_manual(epi_stats_sig, label = "p.adj.signif",
                     xmin = "group1", xmax = "group2", y.position = "y.position", tip.length = 0.01)
  



(wrap_elements(p_bestfeatclass) / (p_imp_epi | p_freq_epi)) +
  plot_layout(heights = c(1, 1.5)) +
  plot_annotation(tag_levels = "A",
                  theme = theme(plot.tag = element_text(size = 16, face = "bold", family = "sans")))  &
  theme(plot.tag = element_text(face = "bold", size = 16))




imp_summary[
  CurveGroup == "EPI-informed"
][order(-PctImp)]

epi_gain_summary[
  order(-MeanDelta)
]
















### DSM3
table(grepl("CRG", best_parsimonious_models[DSM == "DSM3"]$ShortLabel))
table(best_parsimonious_models[DSM == "DSM3"]$FeatureSpaceTx)

table(grepl("CRG", best_parsimonious_models[DSM != "DSM3"]$ShortLabel))
table(best_parsimonious_models[DSM != "DSM3"]$FeatureSpaceTx)

prop.table(table(grepl("CRG", best_parsimonious_models[DSM == "DSM3"]$ShortLabel)))
prop.table(table(grepl("CRG", best_parsimonious_models[DSM == "DSM3"]$Label)))

tab_crg <- table(DSM3 = best_parsimonious_models$DSM == "DSM3",
                 CRG  = grepl("CRG", best_parsimonious_models$Label))

tab_crg

fisher.test(tab_crg)



prop.table(table(best_parsimonious_models$FeatureSpaceTx,
                 best_parsimonious_models$DSM),
           margin = 2) * 100


best_parsimonious_models[,
                         .(MedianFeatures = median(TotalFeatures),
                           MeanFeatures   = mean(TotalFeatures)),
                         by = DSM]


ggplot(
  best_parsimonious_models,
  aes(DSM, TotalFeatures)
) +
  geom_violin() +
  geom_boxplot(width = 0.15)


imp_dsm <- imp_curve[,
                     .(MeanImp = mean(RelImp)),
                     by = .(DSM, FeatureClassTx)]
ggplot(
  imp_dsm,
  aes(
    FeatureClassTx,
    MeanImp,
    fill = DSM
  )
) +
  geom_col(position = "dodge")



best_parsimonious_models[
  DSM == "DSM3",
  .N,
  by = .(
    FeatureSpaceTx,
    FeatureModel
  )
][order(-N)]



best_parsimonious_models[
  DSM == "DSM3",
  .N,
  by = .(
    FeatureSpaceTx,
    Label
  )
][order(-N)]



best_parsimonious_models[
  ,
  HasTx := grepl("Expr|Tx|Coexpr|1vs1|NORED", Label)
]

best_parsimonious_models[
  ,
  HasEPI :=
    (grepl("Methyl", Label) & !grepl("No-Methyl", Label)) |
    grepl("ATAC|CRGs|1vs1|NORED", Label)
]


prop.table(
  table(
    best_parsimonious_models$DSM,
    best_parsimonious_models$HasTx
  ),
  margin = 1
)

prop.table(
  table(
    best_parsimonious_models$DSM,
    best_parsimonious_models$HasEPI
  ),
  margin = 1
)


library(data.table)

fam_perf <- results_dt_bp[
  ,
  .(
    MeanPR = mean(PR_AUC_mean, na.rm = TRUE)
  ),
  by = .(
    DSM,
    FeatureModel
  )
]

fam_perf_wide <- dcast(
  fam_perf,
  FeatureModel ~ DSM,
  value.var = "MeanPR"
)

fam_perf_wide[
  ,
  `:=`(
    Delta31 = DSM3 - DSM1,
    Delta32 = DSM3 - DSM2
  )
]

fam_perf_wide[
  order(Delta31)
]


library(ggplot2)

ggplot(
  fam_perf_wide,
  aes(
    reorder(FeatureModel, Delta31),
    Delta31
  )
) +
  geom_col() +
  coord_flip() +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  labs(
    x = "",
    y = "DSM3 - DSM1 PR-AUC"
  ) +
  theme_bw()


interesting <- c(
  "+ Methyl",
  "Methyl +",
  "DEA-Methyl",
  "MUTEX-Methyl",
  "MUTEX-M",
  "1v1",
  "1vs1",
  "NORED",
  "CRGs",
  "ATAC",
  "Baseline",
  "Base"
)

pattern <- paste(c("\\+ Methyl", "^Methyl \\+", "DEA-Methyl", "MUTEX-Methyl",
                   "MUTEX-M", "1v1", "1vs1", "NORED", "CRGs", "ATAC", "Baseline", "Base"),
                 collapse = "|"
                 )

dt_plot <- results_dt_bp[grepl(pattern, Label)]
# 
# aa1 <- results_dt_bp[grepl(interesting, Label),
#               .(MeanPR = mean(PR_AUC_mean)),
#   by = .(
#     DSM,
#     Label,
#     Learner
#   )
# ]


ggplot(
  dt_plot,
  aes(
    DSM,
    PR_AUC_mean,
    colour = ShortLabel,
    group = ShortLabel
  )
) +
  stat_summary(
    fun = mean,
    geom = "line",
    linewidth = 1
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    size = 3
  ) +
  theme_bw()


epi_models <- c(
  "Baseline",
  "Met",
  "Met+CRGs",
  "Met+ATAC",
  "CRGs+ATAC",
  "Full EPI"
)

epi_summary <- results_dt_bp[
  Comparison %in% epi_models,   # or whatever column stores these
  .(
    MeanPR = mean(PR_AUC_mean)
  ),
  by = .(
    DSM,
    Comparison
  )
]



prog_compare <- c("Baseline", "Met", "Met+CRGs", "Met+ATAC", "CRGs+ATAC", "Full EPI")

# cp_progressive <- c("GEN_basic_cp",
#                     "GEN_met_cp", "GEN_met_cp_CRGS", "GEN_met_cp_ATAC", "GEN_cp_CRGS_ATAC", "GEN_EPI_basic_cp")
# 
# kr_progressive <- c("GEN_basic_kr",
#                     "GEN_met_kr", "GEN_met_kr_CRGS", "GEN_met_kr_ATAC", "GEN_kr_CRGS_ATAC", "GEN_EPI_basic_kr")


cp_progressive2 <- c("GEN_nomet", "GEN_basic_cp", "GEN_met_cp", "GEN_met_cp_CRGS", "GEN_met_cp_ATAC", "GEN_cp_CRGS_ATAC",
                     "GEN_EPI_basic_cp")

prog_both <- results_dt_bp[FeatureModel %in% cp_progressive][, Comparison := prog_compare[match(FeatureModel, cp_progressive)]
  ][, Pathway := "CP"]

ggplot(prog_both, aes(factor(Comparison, levels = c("Baseline", "Met", "Met+CRGs", "Met+ATAC", "CRGs+ATAC", "Full EPI")),
                      PR_AUC_mean, colour = Learner, shape = Pathway, linetype = Pathway,
                      group = interaction(Learner, Pathway))) +
  geom_line() +
  geom_point(size = 3) +
  facet_wrap(~DSM) +
  scale_color_manual(values = learner_colors)
























results_dt_bp[
  ,
  FeatureClass := fifelse(
    grepl("MUTEX", Label),
    "MUTEX",
    fifelse(
      grepl("Methyl", Label),
      "Methyl",
      fifelse(
        grepl("CRG", Label),
        "CRG",
        fifelse(
          grepl("ATAC", Label),
          "ATAC",
          fifelse(
            grepl("Expr|Coexpr", Label),
            "Tx",
            "Other"
          )
        )
      )
    )
  )
]

class_perf <- results_dt_bp[
  ,
  .(
    MeanPR = mean(PR_AUC_mean)
  ),
  by = .(
    DSM,
    FeatureClass
  )
]

ggplot(
  class_perf,
  aes(
    DSM,
    MeanPR,
    colour = FeatureClass,
    group = FeatureClass
  )
) +
  geom_line() +
  geom_point(size = 3) +
  theme_bw()


epi_gain <- results_dt_bp[
  Approach == "EPIVALUE"
]



epi_gain[
  ,
  .(
    MeanPR = mean(PR_AUC_mean)
  ),
  by = .(
    DSM,
    Comparison
  )
]


ggplot(
  epi_gain,
  aes(
    Comparison,
    PR_AUC_mean,
    colour = DSM
  )
) +
  stat_summary(
    fun = mean,
    geom = "line",
    aes(group = DSM)
  ) +
  stat_summary(
    fun = mean,
    geom = "point"
  ) +
  theme_bw()




fam_stats <- results_dt_bp[
  ,
  {
    d13 <- wilcox.test(
      PR_AUC_mean[DSM == "DSM1"],
      PR_AUC_mean[DSM == "DSM3"]
    )
    
    list(
      p = d13$p.value
    )
  },
  by = FeatureModel
]

fam_stats[, padj := p.adjust(p, "BH")]





































best_parsimonious_models[
  ,
  HasPath :=
    grepl("PATH", FeatureModel)
]

prop.table(
  table(
    best_parsimonious_models$DSM,
    best_parsimonious_models$HasPath
  ),
  margin = 1
)




imp_curve[DSM == "DSM3",
          .(MeanImp = mean(RelImp)),
          by = .(FeatureFamily)][order(-MeanImp)]

# ((p_bestfeatclass | p_classimp) / 
#     (p_annimp | p_annfreq) + plot_layout(widths = c(1, 1))) +
#   plot_layout(guides = "collect", nrow = 2)
#   theme(legend.position = "top")





(p_bestfeatclass / p_imp_epi / p_freq_epi) +
  plot_layout(guides = "collect", heights = c(1, 0.8, 0.8)) &
  theme(legend.position = "top",
        plot.tag = element_text(face = "bold", size = 16),
        plot.tag.position = c(0, 1))

# feature_freq_dsm <- imp_curve[Rank <= 20, .N, by = .(DSM, feature)]
# 
# top_features <- feature_freq_dsm[, .(Total = sum(N)), by = feature][order(-Total)][1:20, feature]
# 
# feature_freq_dsm <- feature_freq_dsm[feature %in% top_features]
# 
# ggplot(
#   feature_freq_dsm,
#   aes(
#     DSM,
#     reorder(feature, N),
#     fill = N
#   )
# ) +
#   geom_tile() +
#   geom_text(aes(label = N)) +
#   scale_fill_viridis_c(option = "magma") +
#   labs(
#     x = NULL,
#     y = NULL,
#     fill = "Frequency"
#   ) +
#   theme_sl()





feature_freq <- imp_curve[Rank <= 20, .N, by = .(feature, FeatureClassTx)] # [order(-N)]

# ggplot(feature_freq[1:20], aes(reorder(feature, N), N, fill = FeatureClassTx)) +
#   geom_col() +
#   coord_flip() +
#   scale_fill_manual(values = omicsgroup_cols) +
#   labs(x = NULL, y = "Winning models where feature is top-20", fill = "Feature class") +
#   theme_sl() 
# # labs(x = NULL, y = "Frequency in top-20 features", fill = "Feature class")


feature_rank <- merge(feature_score, feature_freq, by = c("feature", "FeatureClassTx"))

ggplot(feature_rank, aes(N, TotalImp, colour = FeatureClassTx)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_text(data = feature_rank[N >= 5], aes(label = feature), hjust = -0.1, size = 3) +
  scale_color_manual(values = omicsgroup_cols) +
  labs(x = "Frequency among top-20 features", y = "Cumulative importance", color = "Feature class") +
  theme_sl() 






imp_curve_model[,
                .(MeanPctImp = mean(PctImp)),
                by = .(CurveGroup, FeatureClassTx)]










winner_importance[,
                  TotalImp := sum(RelImp),
                  by = .(Cancer, DSM, FeatureSpace, FeatureClass)]




imp_curve_model <- imp_curve[, 
                             .(Importance = sum(RelImp)),
                             by = .(Cancer, DSM, CurveGroup, ShortLabel, FeatureClassTx)]

imp_curve_model[,
                PctImp := Importance / sum(Importance),
                by = .(Cancer, DSM, CurveGroup, ShortLabel)]




imp_model <- winner_importance[,
                               .(Importance = sum(RelImp)),
                               by = .(Cancer, DSM, ShortLabel, FeatureSpace, FeatureClassTx)]

imp_model[,
          PctImp := Importance / sum(Importance),
          by = .(Cancer, DSM, ShortLabel)]


imp_model2 <- winner_importance[,
                               .(Importance = sum(RelImp)),
                               by = .(feature, Cancer, DSM, ShortLabel, FeatureClassTx)]


imp_model <- winner_importance[,
                               .(Importance = sum(RelImp)),
                               by = .(Cancer, DSM, ShortLabel, FeatureClassTx)]

imp_model[,
          PctImp := Importance / sum(Importance),
          by = .(Cancer, DSM, ShortLabel)]

imp_model[, Cancer := factor(Cancer, levels = cancers)]
imp_model[, FeatureClassTx := factor(FeatureClassTx, levels = c("GEN", "EPI", "Tx"))]
imp_model[, Label := sprintf("%.0f%%", 100 * PctImp)]

# feature_imp_lab <- winner_importance[,
#                                      .(Importance = sum(RelImp), NFeatures = uniqueN(feature)),
#                                      by = .(Cancer, DSM, FeatureClassTx)]


ggplot(imp_model, aes(DSM, PctImp, fill = FeatureClassTx)) +
  geom_col(position = "fill") +
  geom_text(aes(label = Label), 
            position = position_fill(vjust = 0.5), size = 3,colour = "white") +
  facet_wrap(~ Cancer, ncol = 5) +
  scale_fill_manual(values = omicsgroup_cols) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "DSM", y = "% Relative importance", fill = "Feature class") +
  theme_sl()


# ggplot(winner_importance, aes(DSM, TotalImp, fill = FeatureClassTx)) +
#   geom_col(position = "fill") +
#   facet_wrap(~ Cancer)


# featureclass_imp <- winner_importance[,
#                                       .(Importance = sum(RelImp)),
#                                       by = .(Cancer, DSM, ShortLabel, FeatureClass)]
# 
# ggplot(featureclass_imp, aes(FeatureClass, Importance, fill = FeatureClass)) +
#   geom_col() +
#   facet_wrap(~ ShortLabel)




top_feats <- winner_importance[Rank <= 10]
top_feats[,
          .(NFeatures = .N, MeanImp = mean(RelImp), TotalImp = sum(RelImp)),
          by = .(Cancer, DSM, FeatureClass)]


winner_importance[,
                  Rank := frank(-RelImp, ties.method = "first"),
                  by = .(Cancer, DSM, ShortLabel)]

top20 <- winner_importance[Rank <= 20]

top20_summary <- top20[,
                       .(Importance = sum(RelImp)),
                       by = .(Cancer, DSM, FeatureClass)]


ggplot(top20_summary, aes(DSM, Importance, fill = FeatureClass)) +
  geom_col(position = "fill") +
  facet_wrap(~ Cancer)



top20_summary <- top20[,
                       .(Importance = sum(RelImp)),
                       by = .(Cancer, DSM, FeatureClass)]


ggplot(top20_summary, aes(DSM, Importance, fill = FeatureClass)) +
  geom_col(position = "fill") +
  facet_wrap(~ Cancer)



feature_freq <- winner_importance[Rank <= 20,
                                  .N,
                                  by = .(feature, FeatureClassTx)][order(-N)]


ggplot(feature_freq[1:20], aes(reorder(feature, N), N, fill = FeatureClassTx)) +
  geom_col() +
  coord_flip()




feature_freq_dsm <- winner_importance[Rank <= 20, .N, by = .(DSM, feature, FeatureClassTx)]

ggplot(feature_freq_dsm, aes(DSM, reorder(feature, N), fill = N)) +
  geom_tile() +
  facet_grid(FeatureClassTx ~ ., scales = "free_y", space = "free_y") +
  scale_fill_viridis_c(option = "magma") +
  theme_sl()


feature_freq_cancer <- winner_importance[Rank <= 20, .N, by = .(Cancer, feature, FeatureClassTx)]

top_features <- feature_freq[order(-N)][1:20, feature]

feature_freq_cancer <- feature_freq_cancer[feature %in% top_features]

ggplot(feature_freq_cancer, aes(Cancer, feature, fill = N)) +
  geom_tile() +
  facet_grid(FeatureClassTx ~ ., scales = "free_y", space = "free_y") +
  scale_fill_viridis_c(option = "magma") +
  theme_sl()









family_importance <- winner_importance[,
                                       .(MeanImp = mean(Importance, na.rm = TRUE)),
                                       by = .(CurveGroup,family)]










winner_importance <- merge(
  winner_importance,
  feature_family_map,
  by.x = "Feature",
  by.y = "feature",
  all.x = TRUE
)


family_importance <- winner_importance[
  ,
  .(
    MeanImp = mean(Importance, na.rm = TRUE)
  ),
  by = .(
    Cancer,
    DSM,
    FeatureSpace,
    family
  )
]


ggplot(
  family_importance,
  aes(
    family,
    MeanImp,
    fill = family
  )
) +
  geom_col() +
  facet_grid(
    DSM ~ Cancer
  )
# roc_dt <- winner_preds[, {
#   roc_obj <- pROC::roc(response = truth_num, predictor = prob.1, quiet = TRUE)
#   
#   data.table(FPR = 1 - roc_obj$specificities,
#              TPR = roc_obj$sensitivities,
#              ROC_AUC = as.numeric(pROC::auc(roc_obj)))
#     
#   },
#   by = .(Cancer, DSM, OmicsGroup, FeatureModel, Label, ShortLabel, Learner)]
# 
# roc_dt[, Cancer := factor(Cancer, levels = (cancers))]

# pr_dt <- winner_preds[, {
#   
#   pr_obj <- PRROC::pr.curve(scores.class0 = prob.1[truth_num == 1], scores.class1 = prob.1[truth_num == 0], curve = TRUE)
#   
#   data.table(Recall = pr_obj$curve[, 1],
#              Precision = pr_obj$curve[, 2],
#              PR_AUC = pr_obj$auc.integral)
#   },
#   
#   by = .(Cancer, DSM, OmicsGroup, FeatureModel, Label, ShortLabel, Learner)]
# 
# pr_dt[, Cancer := factor(Cancer, levels = (cancers))]






# 
# 
# roc_dtmix <- winner_preds_mix[, {
#   roc_obj <- pROC::roc(response = truth_num, predictor = prob.1, quiet = TRUE)
#   
#   data.table(FPR = 1 - roc_obj$specificities,
#              TPR = roc_obj$sensitivities,
#              ROC_AUC = as.numeric(pROC::auc(roc_obj)))
#   
# },
# by = .(Cancer, DSM, FeatureSpace, FeatureModel, Label, ShortLabel, Learner)]
# 
# roc_dtmix[, Cancer := factor(Cancer, levels = (cancers))]
# 
# winner_labels_mix <- best_parsimonious_models_mix[
#   ,
#   .(Cancer, DSM, FeatureSpace, FeatureModel, Label, ShortLabel, Learner, PR_AUC_mean, TotalFeatures,
#     Curve = sprintf("%s\n%s (%s)\nPR=%.3f | n=%d", FeatureSpace, ShortLabel, Learner, PR_AUC_mean, TotalFeatures))]
# 
# # setnames(winner_labels_mix, "FeatureSpace", "FeatureSpace")
# 
# roc_dtmix2 <- merge(roc_dtmix, winner_labels_mix, by = c("Cancer", "DSM", "FeatureSpace", "Label", "ShortLabel", "Learner"))
# roc_dtmix2[, Cancer := factor(Cancer, levels = (cancers))]
# roc_dtmix2[, FeatureSpace := factor(FeatureSpace, levels = c("GEN", "EPI", "GEN+EPI"))]
# 
# 
# 
# panel_info_mix <- unique(roc_dtmix2[, .(Cancer, DSM, FeatureSpace, Label, ShortLabel, ROC_AUC)])
# panel_info_mix[FeatureSpace == "GEN", `:=`(x = 0.3, y = 0.05)]
# panel_info_mix[FeatureSpace == "EPI", `:=`(x = 0.3, y = 0.25)]
# panel_info_mix[FeatureSpace == "GEN+EPI", `:=`(x = 0.3, y = 0.45)]
# panel_info_mix[, PlotLabel := paste0(ShortLabel, " (", sprintf("%.3f", ROC_AUC), ")")]
# 
# library(ggplot2)
# library(patchwork)
# 
# # roc_cols <- c(GEN = "#377EB8", EPI = "#E41A1C", "GEN+EPI" = "forestgreen")
# 
# make_dsm_plotmix <- function(dsm_name) {
#   
#   ggplot(roc_dtmix2[DSM == dsm_name], aes(FPR, TPR, colour = FeatureSpace)) +
#     geom_path(linewidth = 1.1) +
#     geom_abline(slope = 1, intercept = 0, linetype = 2) +
#     geom_text(data = panel_info_mix[DSM == dsm_name], aes(x = x, y = y, label = PlotLabel, colour = FeatureSpace),
#               inherit.aes = FALSE, hjust = 0, size = 2.6, lineheight = 0.9, show.legend = FALSE) +
#     facet_wrap(~ Cancer, ncol = 5) +
#     scale_colour_manual(values = omicsgroup_cols) +
#     labs(title = dsm_name, x = "FPR", y = "TPR", colour = NULL) +
#     theme_bw() +
#     theme(plot.title = element_text(face = "bold", hjust = 0),
#           strip.text = element_text(face = "bold", size = 10),
#           legend.position = "none")
# }
# 
# p2_dsm1 <- make_dsm_plotmix("DSM1")
# p2_dsm2 <- make_dsm_plotmix("DSM2")
# p2_dsm3 <- make_dsm_plotmix("DSM3")
# 
# final_plot2 <- (p2_dsm1 / p2_dsm2 / p2_dsm3) +
#   plot_layout(ncol = 1, guides = "collect") &
#   theme(legend.position = "right")
# 
# 
# final_plot2
# 
# 
# 
# 
# 
# 
# 
# 
# roc_dtHYB <- winner_predsHYB[, {
#   roc_obj <- pROC::roc(response = truth_num, predictor = prob.1, quiet = TRUE)
#   
#   data.table(FPR = 1 - roc_obj$specificities,
#              TPR = roc_obj$sensitivities,
#              ROC_AUC = as.numeric(pROC::auc(roc_obj)))
#   
# },
# by = .(Cancer, DSM, OmicsGroup, FeatureModel, Label, ShortLabel, Learner)]
# 
# roc_dtHYB[, Cancer := factor(Cancer, levels = (cancers))]
# 
# winner_labelsHYB <- best_parsimonious_modelsHYB[
#   ,
#   .(Cancer, DSM, OmicsGroup, FeatureModel, Label, ShortLabel, Learner, PR_AUC_mean, TotalFeatures,
#     Curve = sprintf("%s\n%s (%s)\nPR=%.3f | n=%d", OmicsGroup, ShortLabel, Learner, PR_AUC_mean, TotalFeatures))]
# 
# roc_dt2HYB <- merge(roc_dt, winner_labelsHYB, by = c("Cancer", "DSM", "OmicsGroup", "Label", "ShortLabel", "Learner"))
# roc_dt2HYB[, Cancer := factor(Cancer, levels = (cancers))]
# roc_dt2HYB[, OmicsGroup := factor(OmicsGroup, levels = c("GEN", "EPI"))]
# 
# 
# 
# panel_infoHYB <- unique(roc_dt2[, .(Cancer, DSM, OmicsGroup, Label, ShortLabel, ROC_AUC)])
# panel_infoHYB[OmicsGroup == "GEN", `:=`(x = 0.3, y = 0.05)]
# panel_infoHYB[OmicsGroup == "EPI", `:=`(x = 0.3, y = 0.25)]
# panel_infoHYB[, PlotLabel := paste0(ShortLabel, " (", sprintf("%.3f", ROC_AUC), ")")]
# 
# library(ggplot2)
# library(patchwork)
# 
# roc_cols <- c(GEN = "#377EB8", EPI = "#E41A1C")
# 
# make_dsm_plotHYB <- function(dsm_name) {
#   
#   ggplot(roc_dt2HYB[DSM == dsm_name], aes(FPR, TPR, colour = OmicsGroup)) +
#     geom_path(linewidth = 1.1) +
#     geom_abline(slope = 1, intercept = 0, linetype = 2) +
#     geom_text(data = panel_infoHYB[DSM == dsm_name], aes(x = x, y = y, label = PlotLabel, colour = OmicsGroup),
#               inherit.aes = FALSE, hjust = 0, size = 2.6, lineheight = 0.9) +
#     facet_wrap(~ Cancer, ncol = 5) +
#     scale_colour_manual(values = roc_cols) +
#     labs(title = dsm_name, x = "FPR", y = "TPR", colour = NULL) +
#     theme_bw() +
#     theme(plot.title = element_text(face = "bold", hjust = 0),
#           strip.text = element_text(face = "bold", size = 10),
#           legend.position = "none")
# }
# 
# pHYB_dsm1 <- make_dsm_plotHYB("DSM1")
# pHYB_dsm2 <- make_dsm_plotHYB("DSM2")
# pHYB_dsm3 <- make_dsm_plotHYB("DSM3")
# 
# final_plotHYB <- (pHYB_dsm1 / pHYB_dsm2 / pHYB_dsm3) +
#   plot_layout(ncol = 1, guides = "collect") &
#   theme(legend.position = "right")
# 
# 
# final_plotHYB
# 
# 



# roc_dt2 <- roc_dt2[order(OmicsGroup)]

# ggplot(roc_dt2, aes(FPR, TPR, colour = Curve)) +
#   geom_path(linewidth = 1.2) +
#   geom_abline(slope = 1, intercept = 0, linetype = 2) +
#   facet_grid(DSM ~ Cancer) +
#   theme_bw()

# ggplot(roc_dt2, aes(FPR, TPR, colour = OmicsGroup)) +
#   geom_path(linewidth = 1.1) +
#   geom_abline(slope = 1, intercept = 0, linetype = 2) +
#   geom_text(data = panel_info, aes(x = x, y = y, label = PlotLabel, colour = OmicsGroup),
#             inherit.aes = FALSE, hjust = 0, size = 2.8) +
#   facet_grid(DSM ~ Cancer) +
#   scale_colour_manual(values = c(GEN = "#377EB8", EPI = "#E41A1C")) +
#   coord_equal() +
#   theme_bw()
# 
# 
# cancer_layout <- data.table(Cancer = c("HNSC", "ESCA_AC", "ESCA_SCC", "STAD", "LIHC",
#                                        "CHOL", "PAAD", "COAD", "READ", "COADREAD"),
#                             CancerRow = c(rep("Row1", 5), rep("Row2", 5)),
#                             CancerCol = c(paste0("C", 1:5), paste0("C", 1:5)))


# roc_dt3 <- merge(roc_dt2, cancer_layout, by = "Cancer")
# panel_info2 <- merge(panel_info, cancer_layout, by = "Cancer")
# 
# roc_dt3[, CancerFacet := Cancer]
# 
# ggplot(roc_dt3, aes(FPR, TPR, colour = OmicsGroup)) +
#   geom_path(linewidth = 1.1) +
#   geom_abline(slope = 1, intercept = 0, linetype = 2) +
#   geom_text(data = panel_info2, aes(x = x, y = y, label = PlotLabel, colour = OmicsGroup),
#             inherit.aes = FALSE, hjust = 0, size = 2.8) +
#   facet_grid(DSM + CancerRow ~ CancerFacet) +
#   scale_colour_manual(values = c(GEN = "#377EB8", EPI = "#E41A1C")) +
#   coord_equal() +
#   theme_bw()












# best_parsimonious_models <- results_dt[,{
#   best_pr <- max(PR_AUC_mean)
#   .SD[PR_AUC_mean >= best_pr - delta_pr][which.min(TotalFeatures)]
#   },
#   by = .(Cancer, DSM, OmicsGroup)]


# best_pr_models <- results_dt[
#   ,
#   {
#     
#     best_pr <- max(PR_AUC_mean)
#     
#     candidates <- .SD[
#       PR_AUC_mean >= (best_pr - delta_pr)
#     ]
#     
#     candidates[which.min(TotalFeatures)]
#     
#   },
#   by = .(Cancer, DSM, OmicsGroup)
# ]


# best_pr_models <- results_dt[
#   ,
#   {
#     
#     best_pr <- max(PR_AUC_mean)
#     
#     candidates <- .SD[
#       PR_AUC_mean >= best_pr - PR_AUC_sd
#     ]
#     
#     candidates[which.min(TotalFeatures)]
#     
#   },
#   by = .(Cancer, DSM, OmicsGroup)
# ]

# 
# best_pr_models[
#   ,
#   .(
#     Cancer,
#     DSM,
#     OmicsGroup,
#     Catalogs,
#     FeatureModel,
#     Learner,
#     PR_AUC_mean,
#     ROC_AUC_mean,
#     run
#   )
# ]


# tmp <- winner_preds[
#   Cancer == "HNSC" &
#     DSM == "DSM1" &
#     OmicsGroup == "GEN"
# ]
# 
# roc_obj <- pROC::roc(
#   response = tmp$truth_num,
#   predictor = tmp$prob.1,
#   quiet = TRUE
# )
# 
# auc(roc_obj)
# 
# plot(roc_obj)

# 
# lab_dt <- unique(roc_dt[, .(Cancer, DSM, OmicsGroup, FeatureModel, Label, ROC_AUC)])
# lab_dt[, Curve := sprintf("%s: %s (AUC=%.3f)", OmicsGroup, Label, ROC_AUC)]
# 
# roc_dt2 <- merge(roc_dt, lab_dt, by = c("Cancer", "DSM", "OmicsGroup", "FeatureModel", "Label", "ROC_AUC"))
# roc_dt2[, CurveShort := paste0(OmicsGroup, "\n", Label, "\nAUC=", sprintf("%.3f", ROC_AUC))]
# 
# # ggplot(roc_dt[Cancer == "HNSC" & DSM == "DSM1"], aes(x = FPR, y = TPR, colour = OmicsGroup)) +
# #   geom_path(linewidth = 1.2) +
# #   geom_abline(slope = 1, intercept = 0, linetype = 2) +
# #   scale_colour_manual(values = c(GEN = "#377EB8", EPI = "#E41A1C")) +
# #   theme_bw()
# # 
# # 
# # ggplot(roc_dt2[Cancer == "HNSC" & DSM == "DSM1"], aes(FPR, TPR, colour = Curve)) +
# #   geom_path(linewidth = 1.2) +
# #   geom_abline(slope = 1, intercept = 0, linetype = 2) +
# #   theme_bw()
# 
# 
# 
# # ggplot(roc_dt, aes(FPR, TPR, colour = OmicsGroup)) +
# #   geom_path(linewidth = 1) +
# #   geom_abline(slope = 1, intercept = 0, linetype = 2) +
# #   facet_grid(DSM ~ Cancer) +
# #   scale_colour_manual(values = c(GEN = "#377EB8", EPI = "#E41A1C")) +
# #   theme_bw()
# 
# 
# # ggplot(roc_dt2, aes(FPR, TPR, colour = Curve)) +
# #   geom_path(linewidth = 1.2) +
# #   geom_abline(slope = 1, intercept = 0, linetype = 2) +
# #   theme_bw()
# 
# ggplot(roc_dt2, aes(FPR, TPR, colour = OmicsGroup)) +
#   geom_path(linewidth = 1) +
#   geom_abline(slope = 1, intercept = 0, linetype = 2) +
#   facet_grid(DSM ~ Cancer) +
#   scale_colour_manual(values = c(GEN = "#377EB8", EPI = "#E41A1C")) +
#   theme_bw()
# 
# panel_labels <- unique(roc_dt2[, .(Cancer, DSM,
#                                    Label = paste0(OmicsGroup, ": ", Label, "\nAUC=", sprintf("%.3f", ROC_AUC)))])
# 
# ggplot(roc_dt2, aes(FPR, TPR, colour = OmicsGroup)) +
#   geom_path(linewidth = 1.1) +
#   geom_abline(slope = 1, intercept = 0, linetype = 2) +
#   facet_grid(DSM ~ Cancer) +
#   scale_colour_manual(values = c(GEN = "#377EB8", EPI = "#E41A1C")) +
#   coord_equal() +
#   theme_bw()
# 

# facet_labels <- dcast(best_parsimonious_models[, .(Cancer, DSM, OmicsGroup, Label, ROC_AUC_mean)],
#                       Cancer + DSM ~ OmicsGroup,
#                       value.var = c("Label", "ROC_AUC_mean"))
# 
# facet_labels[, PanelLabel := paste0(Cancer, "\n", Label_GEN, " vs ", Label_EPI)]
# 
# auc_labels <- unique(roc_dt2[, .(Cancer, DSM, OmicsGroup, ROC_AUC)])
# auc_labels[OmicsGroup == "GEN", `:=`(x = 0.65, y = 0.15)]
# auc_labels[OmicsGroup == "EPI", `:=`(x = 0.65, y = 0.05)]
# auc_labels[, Label := paste0(OmicsGroup, ": AUC = ", sprintf("%.3f", ROC_AUC))]



roc_dt3 <- merge(roc_dt2, facet_labels[, .(Cancer, DSM, PanelLabel)], by = c("Cancer", "DSM"))

# roc_dt2 <- merge(roc_dt, facet_labels[, .(Cancer, DSM, PanelLabel)], by = c("Cancer", "DSM"))


ggplot(roc_dt3, aes(FPR, TPR, colour = OmicsGroup)) +
  geom_path(linewidth = 1.1) +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  geom_text(data = auc_labels, aes(x = x, y = y, label = Label, colour = OmicsGroup),
            inherit.aes = FALSE, hjust = 0, size = 3) +
  facet_wrap( ~ PanelLabel, scales = "fixed", ncol = 10) +
  scale_colour_manual(values = c(GEN = "#377EB8", EPI = "#E41A1C")) +
  theme_bw()





for(cc in unique(roc_dt$Cancer)) {
  
  p <- ggplot(
    roc_dt2[Cancer == cc],
    aes(
      FPR,
      TPR,
      colour = Curve
    )
  ) +
    geom_path(linewidth = 1.2) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = 2
    ) +
    facet_wrap(~DSM) +

    theme_bw() +
    ggtitle(cc)
  
  print(p)
}










roc_dt <- winner_preds[
  ,
  {
    
    roc_obj <- pROC::roc(
      response = truth_num,
      predictor = prob.1,
      quiet = TRUE
    )
    
    data.table(
      FPR = 1 - roc_obj$specificities,
      TPR = roc_obj$sensitivities,
      ROC_AUC = as.numeric(pROC::auc(roc_obj))
    )
    
  },
  by = .(
    Cancer,
    DSM,
    OmicsGroup,
    Approach,
    FeatureModel,
    Learner
  )
]


roc_dt <- winner_preds[
  ,
  {
    
    roc_obj <- pROC::roc(
      response = truth_num,
      predictor = prob.1,
      quiet = TRUE
    )
    
    data.table(
      FPR = 1 - roc_obj$specificities,
      TPR = roc_obj$sensitivities,
      ROC_AUC = as.numeric(pROC::auc(roc_obj))
    )
    
  },
  by = .(
    Cancer,
    DSM,
    OmicsGroup,
    Approach,
    FeatureModel,
    Learner
  )
]


pr_dt <- winner_preds[
  ,
  {
    
    pr <- PRROC::pr.curve(
      scores.class0 = prob.1[truth_num == 1],
      scores.class1 = prob.1[truth_num == 0],
      curve = TRUE
    )
    
    data.table(
      Recall = pr$curve[, 1],
      Precision = pr$curve[, 2],
      PRAUC = pr$auc.integral
    )
    
  },
  by = .(
    Cancer,
    DSM,
    OmicsGroup,
    Approach,
    FeatureModel,
    Learner
  )
]


pr_auc_dt <- pr_dt[
  ,
  .(PRAUC = unique(PRAUC)),
  by = .(
    Cancer,
    DSM,
    OmicsGroup,
    FeatureModel,
    Learner
  )
]

pr_dt <- merge(
  pr_dt,
  pr_auc_dt,
  by = c(
    "Cancer",
    "DSM",
    "OmicsGroup",
    "FeatureModel",
    "Learner"
  ),
  suffixes = c("", "_lab")
)

pr_dt[
  ,
  Legend := sprintf(
    "%s (%s, %.3f)",
    OmicsGroup,
    Learner,
    PRAUC
  )
]


ggplot(
  pr_dt,
  aes(
    Recall,
    Precision,
    colour = OmicsGroup
  )
) +
  geom_path(linewidth = 1.2) +
  facet_grid(
    DSM ~ Cancer
  ) +
  scale_colour_manual(
    values = c(
      GEN = "#377EB8",
      EPI = "#D73027"
    )
  ) +
  theme_sl() +
  labs(
    colour = NULL,
    x = "Recall",
    y = "Precision"
  )







## 6. FULL vs NON-REDUNDANT detailed overview -----
## best_modellearner instead of summary_dt or summary_dt_noweights

best_modellearner <- summary_dt_noweights[, {
  best_pr <- max(PR_AUC_mean)
  
  candidates <- .SD[PR_AUC_mean >= best_pr - 0.005]
  candidates[1]
  },
  
  by = .(Cancer, DSM, Approach, FeatureModel)]



# corr_vs_full_all <- rbindlist(list(
#   dcast(summary_dt[Approach %in% c("CORR","FULL") & Weight == "notW"],
#         DSM + Learner ~ Approach,
#         value.var = "PR_AUC_mean")[, .(DSM, Learner, Metric = "PR-AUC", Delta = CORR - FULL)],
#   dcast(summary_dt[Approach %in% c("CORR","FULL") & Weight == "notW"],
#         DSM + Learner ~ Approach,
#         value.var = "ROC_AUC_mean")[, .(DSM, Learner, Metric = "ROC-AUC", Delta = CORR - FULL)]))
# 
# corr_vs_full_all[, Learner := factor(Learner, levels = c("EN", "RF", "XGB"))]
# 
# 
# ggplot(corr_vs_full_all, aes(Learner, Delta, fill = Learner)) +
#   geom_col() +
#   geom_hline(yintercept = 0, linetype = 2) +
#   facet_grid(DSM ~ Metric) +
#   scale_fill_manual(values = learner_colors) +
#   theme_sl() +
#   labs(y = "Δ Performance (CORR - FULL)", x = NULL)


corr_vs_full <- rbindlist(list(
  dcast(summary_dt[Approach %in% c("CORR","FULL") & Weight == "notW"],
        Cancer + DSM + Learner ~ Approach,
        value.var = "PR_AUC_mean")[, .(Cancer, DSM, Learner, Metric = "PR-AUC", Delta = CORR - FULL)],
  dcast(summary_dt[Approach %in% c("CORR","FULL") & Weight == "notW"],
        Cancer + DSM + Learner ~ Approach,
        value.var = "ROC_AUC_mean")[, .(Cancer, DSM, Learner, Metric = "ROC-AUC", Delta = CORR - FULL)]))

corr_vs_full[, Cancer := factor(Cancer, levels = rev(cancers))]

ggplot(corr_vs_full, aes(DSM, Cancer, fill = Delta)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.3f", Delta))) +
  facet_grid(Metric ~ Learner) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  labs(fill = "Δ (NORED - FULL)") +
  theme_sl() +
  theme(legend.position = "right")


corr_vs_full[, Cancer := factor(Cancer, levels = (cancers))]

p_pr <- ggplot(corr_vs_full[Metric == "PR-AUC"], aes(Learner, Delta, fill = Learner)) +
  geom_col() +
  geom_hline(yintercept = 0, linetype = 2) +
  facet_grid(DSM ~ Cancer) +
  scale_fill_manual(values = learner_colors) +
  theme_sl() +
  labs(y = "Δ PR-AUC (NORED - FULL)", x = NULL)

p_roc <- ggplot(corr_vs_full[Metric == "ROC-AUC"], aes(Learner, Delta, fill = Learner)) +
  geom_col() +
  geom_hline(yintercept = 0, linetype = 2) +
  facet_grid(DSM ~ Cancer) +
  scale_fill_manual(values = learner_colors) +
  theme_sl() +
  labs(y = "Δ ROC-AUC (NORED - FULL)", x = NULL)

(p_pr / p_roc) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")





## 7. FEATEXPLORE weights effect -----
metrics_dt_weight <- rbindlist(list(
  summary_dt[, .(Approach, Weight, value = PR_AUC_mean, Metric = "PR-AUC"), by = .(DSM)],
  summary_dt[, .(Approach, Weight, value = ROC_AUC_mean, Metric = "ROC-AUC"), by = .(DSM)]))


level_order <- c("notW", "W2", "W5", "W10")

ggplot(metrics_dt_weight[Approach == "FEATEX"], aes(x = Weight, y = value, fill = Weight)) +
  geom_boxplot(width = 0.6, outlier.shape = NA) +
  facet_grid(Metric ~ DSM, scales = "free_y") +
  scale_fill_manual(values = featex_RF_weights) +
  theme_classic(base_size = 13) +
  theme(legend.position = "none",
        strip.text = element_text(face = "bold", size = 14),
        plot.title = element_text(face = "bold")) +
  labs(title = "Effect of class weights in FEAT EXPLORATION (RF) models")



featex_RF_weights <- c("1"  = "#BDBDBD",
                       "2"  = "#C6DBEF",
                       "5"  = "#6BAED6",
                       "10" = "#2171B5")

metrics_dt_weight <- rbindlist(list(
  summary_dt[, .(Cancer, Approach, DSM, Weight, value = PR_AUC_mean, Metric = "PR-AUC")],
  summary_dt[, .(Cancer, Approach, DSM, Weight, value = ROC_AUC_mean, Metric = "ROC-AUC")]))

metrics_dt_weight[, Cancer := factor(Cancer, levels = (cancers))]
metrics_dt_weight[, Weight := factor(Weight, levels = c("notW", "W2", "W5", "W10"))]
metrics_dt_weight[, Weight2 := factor(Weight,
                                      levels = c("notW", "W2", "W5", "W10"),
                                      labels = c("1", "2", "5", "10"))]

p_pr_weight <- ggplot(metrics_dt_weight[Approach == "FEATEX" & Metric == "PR-AUC"],
       aes(Weight2, value, fill = Weight2)) +
  geom_boxplot() +
  facet_grid(DSM ~ Cancer) +
  scale_fill_manual(values = featex_RF_weights) +
  labs(y = "PR-AUC", x = "Class weight") +
  theme_sl() +
  theme(legend.position = "none")

p_roc_weight <- ggplot(metrics_dt_weight[Approach == "FEATEX" & Metric == "ROC-AUC"],
       aes(Weight2, value, fill = Weight2)) +
  geom_boxplot() +
  facet_grid(DSM ~ Cancer) +
  scale_fill_manual(values = featex_RF_weights) +
  labs(y = "ROC-AUC", x = "Class weight") +
  theme_sl() +
  theme(legend.position = "none")

(p_pr_weight / p_roc_weight) +
  plot_layout(guides = "collect") # & theme(legend.position = "top")

# weight_dt <- summary_dt[grepl("^M", FeatureModel)]

# weight_summary <- weight_dt[, .(PRAUC = mean(PR_AUC_mean, na.rm = TRUE)), by = .(DSM, Weight)]
# 
# ggplot(weight_summary, aes(Weight, PRAUC, group = 1)) +
#   geom_line(linewidth = 1.2, colour = featex_RF_weights["W10"]) +
#   geom_point(aes(fill = Weight), shape = 21, size = 4) +
#   facet_wrap(~DSM, ncol = 1) +
#   scale_fill_manual(values = featex_RF_weights) +
#   theme_sl()

## 8. FEATEXPLORE prediction per independent family -----
m1mutex_dt <- best_modellearner[FeatureModel %in% 
                                  c("M1_DE", "M1_P", "M1_A", "M1_C",
                                    "M6_MUTEX_sUU", "M6_MUTEX_sOO", "M6_MUTEX_sUO", "M6_MUTEX_sOU")]

m1mutex_dt <- merge(m1mutex_dt, featex_catalog[, .(FeatureModel, Label)], by = "FeatureModel")
m1mutex_dt[, Family := factor(Label, levels = c("DEA", "PATH", "ATAC", "COEXPR", "UU", "OO", "UO", "OU"))]
m1mutex_dt[, FeatureGroup := ifelse(Family %in% c("DEA", "PATH", "ATAC", "COEXPR"), as.character(Family), "MUTEX")]
m1mutex_dt[, MutexSubtype := ifelse(Family %in% c("UU", "OO", "UO", "OU"), as.character(Family), "Feature")]


family_cols <- c(DEA = DEA, PATH = PATHS, ATAC = ATACfeat, COEXPR = CORR, UU = MUTEX, OO = MUTEX, UO = MUTEX, OU = MUTEX)
mutex_shapes <- c(DEA = 16, PATH = 16, ATAC = 16, COEXPR = 16, UU = 25, OO = 24, UO = 23, OU = 22)

# ggplot(m1mutex_dt, aes(Family, PR_AUC_mean, colour = FeatureGroup, fill = FeatureGroup, shape = MutexSubtype)) +
#   geom_point(size = 4) +
#   facet_wrap(~DSM, ncol = 3) +
#   scale_colour_manual(name = "Feature family",
#                       values = c(DEA = DEA, PATH = PATHS, ATAC = ATACfeat, COEXPR = CORR, MUTEX = MUTEX)) +
#   scale_fill_manual(name = "Feature family",
#                     values = c(DEA = DEA, PATH = PATHS, ATAC = ATACfeat, COEXPR = CORR, MUTEX = MUTEX)) +
#   scale_shape_manual(name = "MUTEX subtype", values = c(UU = 25, OO = 24, UO = 23, OU = 22, Feature = 16),
#                      breaks = c("UU", "OO", "UO", "OU")) +
#   theme_sl() +
#   labs(x = NULL, y = "PR-AUC")


ggplot(m1mutex_dt, aes(Family, PR_AUC_mean, fill = FeatureGroup)) +
  geom_violin(alpha = .8) +
  geom_boxplot(width = .15, outlier.shape = NA) +
  scale_fill_manual(name = "Feature family",
                    values = c(DEA = DEA, PATH = PATHS, ATAC = ATACfeat, COEXPR = CORR, MUTEX = MUTEX)) +
  facet_wrap(~DSM) +
  theme_sl() +
  labs(x = NULL, y = "PR-AUC")


family_perf_pr <- m1mutex_dt[, .(MeanPR = mean(PR_AUC_mean)), by = .(Cancer, DSM, Family)]
family_perf_pr[, Cancer := factor(Cancer, levels = rev(cancers))]

ggplot(family_perf_pr, aes(Family, Cancer, fill = MeanPR)) +
  geom_tile() +
  facet_wrap(~DSM) +
  scale_fill_viridis_c(option = "magma") +
  scale_colour_identity() +
  labs(fill = "Mean PR-AUC") +
  theme_sl() +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))


family_perf_roc <- m1mutex_dt[, .(MeanROC = mean(ROC_AUC_mean)), by = .(Cancer, DSM, Family)]
family_perf_roc[, Cancer := factor(Cancer, levels = rev(cancers))]

ggplot(family_perf_roc, aes(Family, Cancer, fill = MeanROC)) +
  geom_tile() +
  facet_wrap(~DSM) +
  scale_fill_viridis_c(option = "magma") +
  scale_colour_identity() +
  labs(fill = "Mean ROC-AUC") +
  theme_sl() +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))

### ... 8.1. M6 and M7 MUTEX subfamily contribution -----
# mutex_dt <- summary_dt[FeatureModel %in% c("M6_MUTEX_1vs1", "M6_MUTEX_4vs4", "M6_MUTEX_4vs1", "M6_MUTEX_sUU",
#                                            "M6_MUTEX_sOO", "M6_MUTEX_sUO", "M6_MUTEX_sOU") & Weight == "notW"]
# 
# mutex_dt[, Family := factor(FeatureModel, levels = c("M6_MUTEX_1vs1", "M6_MUTEX_4vs4", "M6_MUTEX_4vs1", "M6_MUTEX_sUU",
#                                                      "M6_MUTEX_sOO", "M6_MUTEX_sUO", "M6_MUTEX_sOU"),
#                             labels = c("1vs1", "4vs4", "4vs1", "sUU", "sOO", "sUO", "sOU"))]
# 
# mutex_mean <- mutex_dt[, .(MeanPR = mean(PR_AUC_mean)), by = .(DSM, Family)]
# 
# ggplot(mutex_mean, aes(y = MeanPR, x = reorder(Family, MeanPR), group = 1)) +
#   geom_line(colour = MUTEX) +
#   geom_point(colour = MUTEX, size = 4) +
#   facet_wrap(~DSM, ncol = 3) +
#   theme_sl() +
#   labs(y = NULL, x = "Mean PR-AUC")

mutex_compare <- rbindlist(list(
  best_modellearner[FeatureModel %in% c("M6_MUTEX_1vs1", "M6_MUTEX_4vs4", "M6_MUTEX_4vs1", "M6_MUTEX_sUU", "M6_MUTEX_sOO",
                                        "M6_MUTEX_sUO", "M6_MUTEX_sOU")][, ModelSet := "M6 only"],
  best_modellearner[FeatureModel %in% c("M7_ALL_M_1vs1", "M7_ALL_M_4vs4", "M7_ALL_M_4vs1", "M7_ALL_M_sUU", "M7_ALL_M_sOO",
                                        "M7_ALL_M_sUO", "M7_ALL_M_sOU")][, ModelSet := "M7 integrated"]))


mutex_compare <- merge(mutex_compare, featex_catalog[, .(FeatureModel, Feat_FeatureFocus)], by = "FeatureModel")
mutex_compare[, Family := factor(Feat_FeatureFocus, levels = c("1vs1", "4vs4", "4vs1", "UU", "OO", "UO", "OU"))]
mutex_compare_cols <- c("M6 only" = MUTEX, "M7 integrated" = approach_colors[["FULL"]])

submutex_cols <- c("1vs1" = "#CDB4DB", "4vs1" = "#A06CD5", "4vs4" = "#7B2CBF",
                   "OO"   = "#F8C8E0", "OU"   = "#EE9BCE", "UO"   = "#D96BB3", "UU"   = "#B5179E")

ggplot(mutex_compare, aes(Family, PR_AUC_mean, fill = Feat_FeatureFocus)) +
  geom_violin(alpha = .8) +
  geom_boxplot(width = .15, outlier.shape = NA) +
  scale_fill_manual(name = "Feature family", values = submutex_cols) +
  facet_wrap(~DSM) +
  theme_sl() +
  labs(x = NULL, y = "PR-AUC")


# ggplot(mutex_compare, aes(Feat_FeatureFocus, PR_AUC_mean, colour = ModelSet, group = ModelSet)) +
#   geom_line(linewidth = 1) +
#   geom_point(size = 4) +
#   facet_wrap(~DSM, ncol = 3) +
#   scale_colour_manual(values = mutex_compare_cols) +
#   theme_sl() +
#   labs(x = NULL, y = "PR-AUC", colour = NULL)
# 
# ggplot(mutex_compare, aes(Feat_FeatureFocus, ROC_AUC_mean, colour = ModelSet, group = ModelSet)) +
#   geom_line(linewidth = 1) +
#   geom_point(size = 4) +
#   facet_wrap(~DSM, ncol = 3) +
#   scale_colour_manual(values = mutex_compare_cols) +
#   theme_sl() +
#   labs(x = NULL, y = "ROC-AUC", colour = NULL)



mutex_wide_pr <- dcast(mutex_compare,
                       Cancer + DSM + Feat_FeatureFocus ~ ModelSet,
                       value.var = "PR_AUC_mean")

mutex_wide_pr[, Delta := `M7 integrated` - `M6 only`]
mutex_wide_pr[, Cancer := factor(Cancer, levels = rev(cancers))]
mutex_wide_pr[, Group := ifelse(Feat_FeatureFocus %in% c("1vs1", "4vs1", "4vs4"), "Omics pairs", "Omics effects")]

lim <- max(abs(mutex_wide_pr$Delta))

p_mutex_pairs <- ggplot(mutex_wide_pr[Group == "Omics pairs"], aes(Feat_FeatureFocus, Cancer, fill = Delta)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.02f", Delta)), size = 4) +
  facet_grid(~ DSM) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-lim, lim),
                       name = "Δ PR-AUC\n(Integrated - MUTEX)") +
  labs(x = "MUTEX subfamily") +
  theme_sl() +
  theme(legend.position = "right") +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))

p_mutex_effects <- ggplot(mutex_wide_pr[Group == "Omics effects"], aes(Feat_FeatureFocus, Cancer, fill = Delta)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.02f", Delta)), size = 4) +
  facet_grid(~ DSM) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-lim, lim),
                       name = "Δ PR-AUC\n(Integrated - MUTEX)") +
  labs(x = "MUTEX subfamily") +
  theme_sl() +
  theme(legend.position = "right") +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))


(p_mutex_pairs / p_mutex_effects) +
  plot_layout(guides = "collect") 



mutex_wide_roc <- dcast(mutex_compare,
                       Cancer + DSM + Feat_FeatureFocus ~ ModelSet,
                       value.var = "ROC_AUC_mean")

mutex_wide_roc[, Delta := `M7 integrated` - `M6 only`]
mutex_wide_roc[, Cancer := factor(Cancer, levels = rev(cancers))]
mutex_wide_roc[, Group := ifelse(Feat_FeatureFocus %in% c("1vs1", "4vs1", "4vs4"), "Omics pairs", "Omics effects")]

lim_roc <- max(abs(mutex_wide_roc$Delta))

p_mutex_pairs_roc <- ggplot(mutex_wide_roc[Group == "Omics pairs"], aes(Feat_FeatureFocus, Cancer, fill = Delta)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.02f", Delta)), size = 4) +
  facet_grid(~ DSM) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-lim_roc, lim_roc),
                       name = "Δ ROC-AUC\n(Integrated - MUTEX)") +
  labs(x = "MUTEX subfamily") +
  theme_sl() +
  theme(legend.position = "right") +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))

p_mutex_effects_roc <- ggplot(mutex_wide_roc[Group == "Omics effects"], aes(Feat_FeatureFocus, Cancer, fill = Delta)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.02f", Delta)), size = 4) +
  facet_grid(~ DSM) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-lim_roc, lim_roc),
                       name = "Δ ROC-AUC\n(Integrated - MUTEX)") +
  labs(x = "MUTEX subfamily") +
  theme_sl() +
  theme(legend.position = "right") +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))


(p_mutex_pairs_roc / p_mutex_effects_roc) +
  plot_layout(guides = "collect") 



((p_mutex_pairs / p_mutex_effects) | (p_mutex_pairs_roc / p_mutex_effects_roc) ) +
  plot_layout(guides = "collect")

p_pr <- (p_mutex_pairs / p_mutex_effects) +
  plot_annotation(title = "PR-AUC", theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16)))

p_roc <- (p_mutex_pairs_roc / p_mutex_effects_roc) +
  plot_annotation(title = "ROC-AUC", theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16)))

title_pr <- wrap_elements(grid::textGrob("PR-AUC", gp = grid::gpar(fontsize = 16, fontface = "bold")))
title_roc <- wrap_elements(grid::textGrob("ROC-AUC", gp = grid::gpar(fontsize = 16, fontface = "bold")))

p_pr_col <- (title_pr / p_mutex_pairs / p_mutex_effects) +
  plot_layout(heights = c(0.08, 1, 1))

p_roc_col <- (title_roc / p_mutex_pairs_roc / p_mutex_effects_roc) +
  plot_layout(heights = c(0.08, 1, 1))

(p_pr_col | p_roc_col) +
  plot_layout(guides = "collect")




p_pr_sub <- ggplot(mutex_wide_pr, aes(Feat_FeatureFocus, Delta, fill = Feat_FeatureFocus)) +
  geom_violin() +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  geom_hline(yintercept = 0, linetype = 2) +
  scale_fill_manual(values = submutex_cols) +
  theme_sl() +
  labs(x = NULL, y = "Δ PR-AUC") +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))

p_roc_sub <- ggplot(mutex_wide_roc, aes(Feat_FeatureFocus, Delta, fill = Feat_FeatureFocus)) +
  geom_violin() +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  geom_hline(yintercept = 0, linetype = 2) +
  scale_fill_manual(values = submutex_cols) +
  theme_sl() +
  labs(x = NULL, y = "Δ ROC-AUC") +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))

(p_pr_sub / p_roc_sub)



p_pr_col <- (title_pr / p_pr_sub / p_mutex_pairs / p_mutex_effects) +
  plot_layout(heights = c(0.08, 0.6, 1, 1))

p_roc_col <- (title_roc / p_roc_sub / p_mutex_pairs_roc / p_mutex_effects_roc) +
  plot_layout(heights = c(0.08, 0.6, 1, 1))

(p_pr_col | p_roc_col) +
  plot_layout(guides = "collect")



# ggplot(mutex_wide_roc, aes(Feat_FeatureFocus, Cancer, fill = Delta)) +
#   geom_tile() +
#   geom_text(aes(label = sprintf("%.03f", Delta))) +
#   facet_wrap(~ DSM) +
#   scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
#                        name = "Δ ROC-AUC") +
#   theme_sl() +
#   guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))


# mutex_summary <- mutex_wide[,
#                             .(MedianDelta = median(Delta), IQRDelta = IQR(Delta)),
#                             by = .(DSM, Feat_FeatureFocus)]
# 
# ggplot(mutex_summary, aes(Feat_FeatureFocus, MedianDelta)) +
#   geom_hline(yintercept = 0, linetype = 2) +
#   geom_point(size = 3, colour = MUTEX) +
#   facet_wrap(~ DSM)


# ggplot(mutex_compare, aes(Family, PR_AUC_mean, colour = ModelSet, shape = Family, group = ModelSet)) +
#   geom_line(linewidth = 1) +
#   geom_point(size = 4) +
#   facet_wrap(~DSM, ncol = 3) +
#   scale_shape_manual(values = mutex_shapes) +
#   scale_colour_manual(values = mutex_compare_cols) +
#   theme_sl()


# m1_vs_m4 <- summary_dt[FeatureModel %in% c("M1_DE", "M1_P", "M1_A", "M1_C", "M4_noM") & Weight == "notW"]
# m1_vs_m4[, Family := factor(FeatureModel, levels = c("M1_DE", "M1_P", "M1_A", "M1_C", "M4_noM"),
#                                labels = c("DEA", "PATH", "ATAC", "COEXPR", "ALL-noMUTEX"))]
# 
# 
# ggplot(m1_vs_m4, aes(Family, PR_AUC_mean, colour = Learner, group = Learner)) +
#   geom_line(alpha = 0.7) +
#   geom_point(size = 4) +
#   facet_wrap(~DSM) +
#   scale_colour_manual(values = learner_colors) +
#   theme_sl() +
#   labs(x = NULL, y = "PR-AUC")



### ... 8.2. General overview simplified  -----
baseline_dt <- best_modellearner[FeatureModel %in% c("M0_base", "M0_base_A", "M1_DE", "M1_P", "M1_A", "M1_C", "M4_noM",
                                                     "M6_MUTEX_sUU", "M6_MUTEX_sOO", "M7_ALL_M_sUU", "M7_ALL_M_sOO")]

baseline_dt <- merge(baseline_dt, featex_catalog[, .(FeatureModel, Feat_ClassLabel, Feat_Class)], by = "FeatureModel")

group_cols <- c(Baseline = "#5DA5DA",
                "Single family" = "grey50",
                "MUTEX subfamilies" = MUTEX,
                "Family exclusion" = "#E69F00",
                "MUTEX exclusion + MUTEX subfamily" = "#009E73")

class_order <- baseline_dt[,
                           .(MedianPR = median(PR_AUC_mean)),
                           by = Feat_ClassLabel][order(MedianPR), Feat_ClassLabel]

baseline_dt[, Feat_ClassLabel := factor(Feat_ClassLabel, levels = class_order)]
# family_summary[, Feat_ClassLabel := factor(Feat_ClassLabel, levels = class_order)]

fam_medians <- baseline_dt[,
                           .(MedianPR = median(PR_AUC_mean)),
                           by = .(DSM, Feat_ClassLabel)]

p_pr_base <- ggplot(baseline_dt, aes(Feat_ClassLabel, PR_AUC_mean, fill = Feat_Class)) +
  geom_violin(alpha = 0.7) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  geom_point(data = fam_medians, aes(x = Feat_ClassLabel, y = MedianPR),
             inherit.aes = FALSE, size = 3, colour = "black") +
  facet_wrap(~ DSM) +
  scale_fill_manual(values = group_cols) +
  labs(y = "PR-AUC mean", x = "Feature Class", fill = "Feature Class") +
  coord_flip() +
  theme_sl()


fam_medians_roc <- baseline_dt[,
                               .(MedianROC = median(ROC_AUC_mean)),
                               by = .(DSM, Feat_ClassLabel)]

p_roc_base <- ggplot(baseline_dt, aes(Feat_ClassLabel, ROC_AUC_mean, fill = Feat_Class)) +
  geom_violin(alpha = 0.7) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  geom_point(data = fam_medians_roc, aes(x = Feat_ClassLabel, y = MedianROC),
             inherit.aes = FALSE, size = 3, colour = "black") +
  facet_wrap(~ DSM) +
  scale_fill_manual(values = group_cols) +
  labs(y = "ROC-AUC mean", x = "Feature Class", fill = "Feature Class") +
  coord_flip() +
  theme_sl()


(p_pr_base / p_roc_base) +
  plot_layout(guides = "collect")

(p_pr_base / p_roc_base) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top",legend.direction = "horizontal")

# baseline_dt[, Label := factor(Label, levels = featex_catalog[order(OrderFam), unique(Label)])]

# ggplot(baseline_dt, aes(Feat_ClassLabel, PR_AUC_mean, colour = Feat_Class)) +
#   geom_point(size = 5) +
#   facet_wrap(~DSM) +
#   scale_colour_manual(values = group_cols) +
#   theme_sl() +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1))

# 
# ggplot(baseline_dt, aes(Feat_ClassLabel, PR_AUC_mean, fill = Feat_Class)) +
#   geom_violin(alpha = 0.8) +
#   geom_boxplot(width = 0.15, outlier.shape = NA) +
#   facet_wrap(~ DSM) +
#   scale_fill_manual(values = group_cols) +
#   theme_sl() 


# featfamily_perf_pr <- baseline_dt[,
#                                   .(MedianPR = median(PR_AUC_mean)),
#                                   by = .(DSM, Feat_ClassLabel)]
# 
# ggplot(featfamily_perf_pr, aes(Feat_ClassLabel, DSM, fill = MedianPR)) +
#   geom_tile() +
#   geom_text(aes(label = sprintf("%.3f", MedianPR))) +
#   scale_fill_viridis_c(option = "magma") +
#   theme_sl()






### ... 8.3. Baseline vs dsl-baseline -----
base_dt <- best_modellearner[FeatureModel %in% c("M0_base", "M0_dSL", "M0_base_A", "M0_dSL_A")]
base_dt[, Pair := fcase(FeatureModel %in% c("M0_base", "M0_dSL"), "No ATAC", 
                        FeatureModel %in% c("M0_base_A", "M0_dSL_A"), "ATAC")]

base_dt[, Model := fcase(FeatureModel %in% c("M0_base", "M0_base_A"), "Baseline", 
                         FeatureModel %in% c("M0_dSL", "M0_dSL_A"),"dSL")]

base_dt[, Pair := factor(Pair, levels = c("No ATAC", "ATAC"))]

base_cols <- c("Baseline" = "#67A9CF", "dSL" = "#F46D43")

# ggplot(base_dt, aes(Pair, PR_AUC_mean, colour = Model, group = Model)) +
#   geom_line(linewidth = 1) +
#   geom_point(size = 4) +
#   facet_wrap(~DSM) +
#   scale_colour_manual(values = base_cols) +
#   theme_sl() +
#   labs(x = NULL, y = "PR-AUC", colour = NULL)


ggplot(base_dt, aes(Pair, PR_AUC_mean, colour = Model, group = interaction(Cancer, Model))) +
  geom_line(alpha = 0.3) +
  geom_point(size = 3) +
  stat_summary(aes(group = Model), fun = median, geom = "line", linewidth = 1.5) +
  stat_summary(aes(group = Model), fun = median,geom = "point", size = 4) +
  scale_colour_manual(values = base_cols) +
  facet_wrap(~DSM) +
  theme_sl() +
  labs(x = NULL, y = "PR-AUC", colour = NULL)



# baseline_wide <- dcast(
#   base_dt,
#   Cancer + DSM + Pair ~ Model,
#   value.var = "PR_AUC_mean"
# )
# 
# baseline_wide[, Delta := dSL - Baseline]
# 
# ggplot(
#   baseline_wide,
#   aes(Pair, Cancer, fill = Delta)
# ) +
#   geom_tile() +
#   geom_text(aes(label = sprintf("%.3f", Delta))) +
#   facet_wrap(~ DSM)









### ... 3.7. All comparison -----
group_order <- c("Base", "Single", "Ex", "subMUTEX", "Integrated") # , "Integrated (all)"

heat_dt <- merge(best_modellearner[Approach == "FEATEX" & !FeatureModel %in% c("M0_dSL", "M0_dSL_A")],
                 featex_catalog[, .(FeatureModel, Feat_ClassLabel, Label)],
                 by = "FeatureModel")

heat_dt[Feat_ClassLabel == "MUTEX-Ex", Feat_ClassLabel := "Ex"]
heat_dt[, Feat_ClassLabel := factor(Feat_ClassLabel, levels = group_order)]
# heat_dt[, Label := factor(Label, levels = featex_catalog[order(-Order), unique(Label)])]

ord_dt <- heat_dt[, .(MeanPR = mean(PR_AUC_mean)), by = .(Feat_ClassLabel, Label)][order(Feat_ClassLabel, MeanPR)]
ord_levels <- ord_dt$Label

heat_dt[, Label := factor(Label, levels = ord_levels)]


p_pr_baseheat <- ggplot(heat_dt, aes(1, Label, fill = PR_AUC_mean)) +
  geom_tile(color = "white") +
  facet_grid(Feat_ClassLabel ~ DSM, scales = "free_y", space = "free_y") +
  # scale_x_discrete(position = "top") +
  scale_fill_viridis_c(option = "magma", begin = 0.15, end = 0.9, name = "PR-AUC") +
  theme_sl() +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.x = element_blank(),
        plot.caption = element_text(hjust = 1, size = 10)) 
  # labs(caption = "MUTEX subfamilies: UU: under-under | UO: under-over | OO: over-over | OU: over-under")


ord_dt_roc <- heat_dt[, .(MeanROC = mean(ROC_AUC_mean)), by = .(Feat_ClassLabel, Label)][order(Feat_ClassLabel, MeanROC)]
ord_roc_levels <- ord_dt_roc$Label

heat_dt[, Label := factor(Label, levels = ord_roc_levels)]


p_roc_baseheat <- ggplot(heat_dt, aes(1, Label, fill = ROC_AUC_mean)) +
  geom_tile(color = "white") +
  facet_grid(Feat_ClassLabel ~ DSM, scales = "free_y", space = "free_y") +
  # scale_x_discrete(position = "top") +
  scale_fill_viridis_c(option = "magma", begin = 0.15, end = 0.9, name = "ROC-AUC") +
  theme_sl() +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.x = element_blank(),
        plot.caption = element_text(hjust = 1, size = 10)) +
  labs(caption = "MUTEX subfamilies: UU: under-under | UO: under-over | OO: over-over | OU: over-under")

(p_pr_baseheat | p_roc_baseheat)


### ... 3.8. FEATEXPLORE all comparison MEAN -----
summary_dt_featex <- merge(best_modellearner[Approach == "FEATEX" & !FeatureModel %in% c("M0_dSL", "M0_dSL_A")],
                           featex_catalog[, .(FeatureModel, Class, FeatureType)],
                           by = "FeatureModel")



family_summary_class <- summary_dt_featex[, .(PR_AUC = max(PR_AUC_mean), ROC_AUC = max(ROC_AUC_mean)),
                                          by = .(DSM, Class)]

family_summary_long_class <- rbindlist(list(family_summary_class[, .(DSM, Class, Metric = "PR-AUC", Score = PR_AUC)],
                                            family_summary_class[, .(DSM, Class, Metric = "ROC-AUC", Score = ROC_AUC)]))
family_summary_long_class[, TextCol := ifelse(Score > median(Score), "black", "white")]

ggplot(family_summary_long_class, aes(DSM, Class, fill = Score)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", Score), colour = TextCol), size = 4) +
  scale_colour_identity() +
  facet_wrap(~Metric) +
  scale_fill_viridis_c(option = "magma", begin = 0.15, end = 0.9) +
  theme_sl()

family_summary_feat <- summary_dt_featex[, .(PR_AUC = max(PR_AUC_mean), ROC_AUC = max(ROC_AUC_mean)),
                                         by = .(DSM, FeatureType)]

family_summary_long_feat <- rbindlist(list(family_summary_feat[, .(DSM, FeatureType, Metric = "PR-AUC", Score = PR_AUC)],
                                           family_summary_feat[, .(DSM, FeatureType, Metric = "ROC-AUC", Score = ROC_AUC)]))
family_summary_long_feat[, TextCol := ifelse(Score > median(Score), "black", "white")]

ggplot(family_summary_long_feat, aes(DSM, FeatureType, fill = Score)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", Score), colour = TextCol), size = 4) +
  scale_colour_identity() +
  facet_wrap(~Metric) +
  scale_fill_viridis_c(option = "magma", begin = 0.15, end = 0.9) +
  theme_sl()


### ... 3.9. FEATEXPLORE + CORR + FULL comparison -----
# all_models_dt <- summary_dt[Weight == "notW" & Approach %in% c("FEATEX", "CORR", "FULL")]
all_models_dt <- merge(summary_dt_noweights[Approach %in% c("FEATEX", "CORR", "FULL") &
                                              !FeatureModel %in% c("M0_dSL", "M0_dSL_A")],
                       overview_catalog,
                       by = "FeatureModel")


all_models_dt[Approach %in% c("FULL", "CORR"), Label := paste0(Approach, " (", Learner, ")")]

label_order <- c("FULL (EN)", "FULL (RF)", "FULL (XGB)", "CORR (EN)", "CORR (RF)", "CORR (XGB)",
                 overview_catalog[!FeatureModel %in% c("FULL", "CORR")][order(OrderFam), Label])

all_models_dt[, Class := factor(Class, levels = c("Global models", "Baseline", "Single families", "MUTEX only",
                                                    "Integrated families"))]

all_models_dt[, Label := factor(Label, levels = label_order)]


all_models_dt[, HeatGroup := fcase(Approach %in% c("FULL", "CORR"), "Global models",
                                   Approach %in% c("FEATEX"), "Feature exploration (RF)")]


ggplot(all_models_dt, aes(1, Label, fill = PR_AUC_mean)) +
  geom_tile(color = "white") +
  facet_grid(HeatGroup ~ DSM, scales = "free_y", space = "free_y") +
  scale_fill_viridis_c(option = "magma", begin = 0.15, end = 0.9, name = "PR-AUC") +
  theme_sl() +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.x = element_blank(),
        plot.caption = element_text(hjust = 1, size = 10)) +
  labs(caption = "MUTEX subfamilies: UU: under-under | UO: under-over | OO: over-over | OU: over-under
       Learner: XGB: XGBoost | RF: Random Forest | EN: Elastic Net")



## 4. Results EPIGEN/EPIVALUE ----
epigen_heat <- merge(best_modellearner[Approach == "EPIGEN" | Approach == "EPIVALUE"],
                     model_catalog[, .(FeatureModel, ClassLabel, Label)],
                     by = "FeatureModel")

# epigen_heat[, DSM_Learner := factor(paste(DSM, Learner, sep = "\n"),
#                                     levels = as.vector(outer(unique(epigen_heat$DSM),
#                                                              c("EN","RF","XGB"), paste, sep = "\n")))]
# 
# ggplot(epigen_heat, aes(Learner, Label, fill = PR_AUC_mean)) +
#   geom_tile(color = "white") +
#   geom_text(aes(label = sprintf("%.2f", PR_AUC_mean)), size = 2.5  ) +
#   facet_grid(ClassLabel ~ DSM, scales = "free_y", space = "free_y") +
#   scale_fill_viridis_c(option = "magma", begin = 0.15, end = 0.9, name = "PR-AUC") +
#   theme_sl() +
#   theme(axis.title = element_blank())
# # axis.text.x = element_text(angle = 45, hjust = 1))

ggplot(
  epigen_heat,
  aes(Label, PR_AUC_mean)
) +
  geom_violin(fill = "grey90") +
  geom_boxplot(width = 0.15) +
  facet_wrap(~ DSM, scales = "free_x") +
  coord_flip() +
  theme_sl()

rank_dt <- epigen_heat[
  ,
  .(Rank = frank(-PR_AUC_mean, ties.method = "average")),
  by = .(Cancer, DSM, ClassLabel)
]

top3_dt <- rank_dt[
  Rank <= 3,
  .N,
  by = .(DSM, ClassLabel)
]

ggplot(
  top3_dt,
  aes(DSM, ClassLabel, fill = N)
) +
  geom_tile() +
  geom_text(aes(label = N))







epigen_sum <- epigen_heat[,
                          .(MedianPR = median(PR_AUC_mean), IQR_PR = IQR(PR_AUC_mean)),
                          by = .(DSM, ClassLabel, Label)]

ggplot(epigen_sum[1:100,], aes(DSM, Label, fill = MedianPR)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.2f", MedianPR)), size = 3) +
  facet_grid(ClassLabel ~ ., scales = "free_y", space = "free_y") +
  scale_fill_viridis_c(option = "magma") +
  theme_sl()


ggplot(epigen_sum %>% filter(DSM == "DSM1"), aes(DSM, Label, fill = MedianPR)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.2f", MedianPR)), size = 3) +
  facet_grid(ClassLabel ~ ., scales = "free_y", space = "free_y") +
  scale_fill_viridis_c(option = "magma") +
  theme_sl()







epigen_sum <- epigen_heat[, 
                          .(PR = mean(PR_AUC_mean)),
                          by = .(Cancer, DSM, ClassLabel, Label)]

ggplot(
  epigen_sum,
  aes(Label, PR, fill = ClassLabel)
) +
  geom_violin() +
  geom_boxplot(
    width = 0.15,
    outlier.shape = NA
  ) +
  facet_wrap(~ DSM, scales = "free_x") +
  coord_flip() +
  theme_sl()





epigen_rank <- epigen_heat[, .(
  Rank = rank(-PR_AUC_mean,
              ties.method = "average")
), by = .(Cancer, DSM, Label)]


epigen_rank_sum <- epigen_rank[, .(
  MedianRank = median(Rank)
), by = .(DSM, Label)]


ggplot(
  epigen_rank_sum,
  aes(Label, PR_AUC_mean, fill = MedianRank)
) +
  geom_violin() +
  geom_boxplot(
    width = 0.15,
    outlier.shape = NA
  ) +
  facet_wrap(~ DSM, scales = "free_x") +
  coord_flip() +
  theme_sl()







get_best_learner <- function(dt,
                             metric = "PR_AUC_mean",
                             delta = NULL){
  
  if(is.null(delta)){
    
    dt[
      ,
      .SD[which.max(get(metric))],
      by = .(Cancer, DSM, FeatureModel)
    ]
    
  } else {
    
    dt[
      ,
      {
        best_val <- max(get(metric))
        
        candidates <-
          .SD[get(metric) >= best_val - delta]
        
        candidates[1]
      },
      by = .(Cancer, DSM, FeatureModel)
    ]
    
  }
}


epigen_best <- get_best_learner(
  epigen_heat,
  metric = "PR_AUC_mean",
  delta = 0.005
)
















epigen_var <- epigen_heat[
  ,
  .(
    MedianPR = median(PR_AUC_mean),
    IQR_PR = IQR(PR_AUC_mean)
  ),
  by = .(Cancer, ClassLabel, Label)
]

ggplot(epigen_var,
       aes(Label, MedianPR)) +
  geom_violin() +
  geom_boxplot(width = .15) +
  facet_wrap(~ ClassLabel,
             scales = "free_x")




# epigen_rank <- epigen_heat[
#   ,
#   .(MedianPR = median(PR_AUC_mean)),
#   by = .(Label, Learner, DSM)
# ]
# 
# ggplot(epigen_rank,
#        aes(Learner, Label, fill = MedianPR)) +
#   geom_tile() +
#   facet_wrap(~ DSM)
# 

# omics_only <- c("GEN_nomet", "GEN_no_metexpr", "GEN_mutex_no_metexpr",
#                 "EPI_met", "EPI_metexpr", "EPI_mutex_metexpr",
#                 "EPI_crgs", "EPI_basic", "EPI_expr", "EPI_coexpr", "EPI_expr_coexpr", "EPI_full")
# 
# omics_dt <- merge(summary_dt_noweights[FeatureModel %in% omics_only],
#                   epigen_catalog[, .(FeatureModel, Label)],
#                   by = "FeatureModel")
# 
# ggplot(omics_dt, aes(interaction(DSM, Learner, sep = "\n"), Label, fill = PR_AUC_mean)) +
#   geom_tile(color = "white") +
#   geom_text(aes(label = sprintf("%.2f", PR_AUC_mean)), size = 3) +
#   scale_fill_viridis_c(option = "magma", begin = 0.15, end = 0.9, name = "PR-AUC") +
#   theme_sl() +
#   theme(axis.title = element_blank(), 
#         axis.text.x = element_text(angle = 45, hjust = 1))

# 
# pathway_dt <- merge(summary_dt_noweights[Approach == "EPIGEN"],
#                     epigen_catalog[, .(FeatureModel, Class, Label)],
#                     by = "FeatureModel")
# 
# pathway_dt <- pathway_dt[Category %in% c("PATHS models", "GEN Pathways", "GEN Transcriptomics + Pathways")]
# 
# ggplot(pathway_dt, aes(interaction(DSM, Learner, sep = "\n"), Label, fill = PR_AUC_mean)) +
#   geom_tile(color = "white") +
#   geom_text(aes(label = sprintf("%.2f", PR_AUC_mean)), size = 2.5) +
#   scale_fill_viridis_c(option = "magma", begin = 0.15, end = 0.9) +
#   theme_sl() +
#   theme(axis.title = element_blank(),
#         axis.text.x = element_text(angle = 45, hjust = 1))



epivalue_heat <- merge(summary_dt_noweights[Approach == "EPIVALUE"],
                       epivalue_catalog[, .(FeatureModel, ClassLabel, Label)],
                       by = "FeatureModel")

ggplot(epivalue_heat, aes(Learner, Label, fill = PR_AUC_mean)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", PR_AUC_mean)), size = 2.2) +
  facet_grid(ClassLabel ~ DSM, scales = "free_y", space = "free_y") +
  scale_fill_viridis_c(option = "magma", begin = 0.15, end = 0.9, name = "PR-AUC") +
  theme_sl() +
  theme(axis.title = element_blank())
        # axis.text.x = element_text(angle = 45, hjust = 1))





cpkr_summary <- merge(
  summary_dt_noweights[
    FeatureModel %in% c("GEN_basic_cp", "GEN_met_cp", "GEN_EPI_basic_cp", "GEN_EPI_core_cp", "GEN_EPI_global_cp",
                        "GEN_basic_kr", "GEN_met_kr", "GEN_EPI_basic_kr", "GEN_EPI_core_kr", "GEN_EPI_global_kr")],
  epivalue_catalog[, .(FeatureModel, Progression, Pathway)], 
  by = "FeatureModel")

cpkr_summary[, Progression := factor(Progression, levels = c("Baseline",
                                                             "+ Methyl",
                                                             "+ Methyl + CRGs + ATAC",
                                                             "+ Methyl-Expr + CRGs + ATAC",
                                                             "+ Methyl-Expr + CRGs + ATAC + Coexpression"))]

ggplot(cpkr_summary,
       aes(Progression, PR_AUC_mean, colour = Learner, group = interaction(Learner, Pathway), linetype = Pathway)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  scale_color_manual(values = learner_colors) +
  facet_wrap(~DSM) +
  theme_sl() +
  labs(x = NULL, y = "PR-AUC") +
  theme(axis.title = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1))



cpkr_summary <- rbindlist(list(
  summary_dt_noweights[
    FeatureModel %in% c("GEN_basic_cp", "GEN_met_cp", "GEN_EPI_basic_cp", "GEN_EPI_core_cp", "GEN_EPI_global_cp")
    ][,
      Stage := c("Baseline", "Met", "Basic EPI", "Core EPI", "Global EPI")[
        match(FeatureModel, c("GEN_basic_cp", "GEN_met_cp", "GEN_EPI_basic_cp", "GEN_EPI_core_cp", "GEN_EPI_global_cp"))]
      ][ , Pathway := "CP"],
  
  summary_dt_noweights[
    FeatureModel %in% c("GEN_basic_kr", "GEN_met_kr", "GEN_EPI_basic_kr", "GEN_EPI_core_kr", "GEN_EPI_global_kr")
    ][,
      Stage := c("Baseline", "Met", "Basic EPI", "Core EPI", "Global EPI")[
        match(FeatureModel, c("GEN_basic_kr", "GEN_met_kr", "GEN_EPI_basic_kr", "GEN_EPI_core_kr","GEN_EPI_global_kr"))]
      ][, Pathway := "KR"]))

cpkr_summary[, Stage := factor(Stage, levels = c("Baseline", "Met", "Basic EPI", "Core EPI", "Global EPI"))]

ggplot(cpkr_summary, aes(Stage, PR_AUC_mean, colour = Learner, group = interaction(Learner, Pathway),
                         linetype = Pathway)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  scale_color_manual(values = learner_colors) +
  facet_wrap(~DSM) +
  theme_sl() +
  labs(y = "PR-AUC")











cp_single <- c("GEN_basic_cp",
               "GEN_basic_cp_DEAmet", "GEN_basic_cp_MUTEXmet", "GEN_met_cp", "GEN_basic_cp_CRGS", "GEN_basic_cp_ATAC")

kr_single <- c("GEN_basic_kr",
               "GEN_basic_kr_DEAmet", "GEN_basic_kr_MUTEXmet", "GEN_met_kr", "GEN_basic_kr_CRGS", "GEN_basic_kr_ATAC")

single_compare <- c("Baseline", "DEA-met", "MUTEX-met", "Methyl", "CRGs", "ATAC")

single_both <- rbindlist(list(
  summary_dt_noweights[FeatureModel %in% cp_single][, Comparison := single_compare[match(FeatureModel, cp_single)]
  ][, Pathway := "CP"],
  summary_dt_noweights[FeatureModel %in% kr_single][, Comparison := single_compare[match(FeatureModel, kr_single)]
  ][, Pathway := "KR"] ))

single_heat <- merge(single_both, epivalue_catalog[, .(FeatureModel, Label)], by = "FeatureModel")

ggplot(single_heat, aes(interaction(Pathway, Learner, sep = "\n"), Comparison, fill = PR_AUC_mean)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", PR_AUC_mean)), size = 3) +
  facet_wrap(~DSM) +
  scale_fill_viridis_c(option = "magma", begin = 0.15, end = 0.9) +
  theme_sl() +
  theme(axis.title = element_blank())

ggplot(single_both,
       aes(x = factor(Comparison, levels = c("Baseline", "DEA-met", "MUTEX-met", "Methyl", "CRGs", "ATAC")),
           y = PR_AUC_mean, color = Learner, shape = Pathway, linetype = Pathway, group = interaction(Learner, Pathway))) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  facet_wrap(~DSM) +
  scale_color_manual(values = learner_colors) +
  theme_sl()





epigen_val_models <- list(
  EPI_basic = combine(DEA_met, MUTEX_met, PATH_crg, ATAC),
  EPI_coexpr = combine(DEA_met, MUTEX_met, PATH_crg, ATAC, COEXPR),
  EPI_expr = combine(DEA_met, MUTEX_metexpr, PATH_crg, ATAC),
  EPI_expr_coexpr = combine(DEA_met, MUTEX_metexpr, PATH_crg, ATAC, COEXPR),
  
  ## FULL EPI: 1
  EPI_full = combine(DEA_met, MUTEX_met, MUTEX_metexpr, PATH_crg, ATAC, COEXPR),
  
  
  ## BASELINE CP
  GEN_basic_cp = combine(DEA_nomet, MUTEX_nomet, PATH_cp),
  
  ## BASELINES CP + 1EPI: 4
  GEN_basic_cp_DEAmet = combine(DEA_nomet, MUTEX_nomet, PATH_cp, DEA_met),
  GEN_basic_cp_MUTEXmet = combine(DEA_nomet, MUTEX_nomet, PATH_cp, MUTEX_met),
  GEN_basic_cp_CRGS = combine(DEA_nomet, MUTEX_nomet, PATH_cp, PATH_crg),
  GEN_basic_cp_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_cp, ATAC),
  
  ## BASELINE CP + MET
  GEN_met_cp = combine(DEA_nomet, MUTEX_nomet, PATH_cp, DEA_met, MUTEX_met),  
  ## BASELINE CP + MET + CRGs
  GEN_met_cp_CRGS = combine(DEA_nomet, MUTEX_nomet, PATH_cp, DEA_met, MUTEX_met, PATH_crg),
  ## BASELINE CP + MET + ATAC
  GEN_met_cp_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_cp, DEA_met, MUTEX_met, ATAC),
  ## BASELINE CP + CRGs + ATAC
  GEN_cp_CRGS_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_cp, PATH_crg, ATAC),
  
  ## BASELINE CP + EPI
  GEN_EPI_basic_cp = combine(DEA_nomet, MUTEX_nomet, PATH_cp, DEA_met, MUTEX_met, PATH_crg, ATAC),
  
  
  ## BASELINE KR 
  GEN_basic_kr = combine(DEA_nomet, MUTEX_nomet, PATH_kr),
  
  ## BASELINE KR + 1EPI: 4
  GEN_basic_kr_DEAmet = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met),
  GEN_basic_kr_MUTEXmet = combine(DEA_nomet, MUTEX_nomet, PATH_kr, MUTEX_met),
  GEN_basic_kr_CRGS = combine(DEA_nomet, MUTEX_nomet, PATH_kr, PATH_crg),
  GEN_basic_kr_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_kr, ATAC),  
  
  ## BASELINE KR + MET
  GEN_met_kr = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met, MUTEX_met),
  ## BASELINES KR + MET + CRGs
  GEN_met_kr_CRGS = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met, MUTEX_met, PATH_crg),
  ## BASELINE KR + MET + ATAC
  GEN_met_kr_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met, MUTEX_met, ATAC),
  ## BASELINE KR + CRGs + ATAC
  GEN_kr_CRGS_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_kr, PATH_crg, ATAC),
  
  ## BASELINE KR + EPI
  GEN_EPI_basic_kr = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met, MUTEX_met, PATH_crg, ATAC),
  
  
  ## EXPRESSION: 3
  GEN_expr_cp = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp),
  
  ## EXPR CP + 1EPI: 4
  GEN_expr_cp_DEAmet = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, DEA_met),
  GEN_expr_cp_MUTEXmet = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, MUTEX_met),
  GEN_expr_cp_CRGS = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, PATH_crg),
  GEN_expr_cp_ATAC = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, ATAC),
  
  ## EXPRESSION CP + METexpr
  GEN_metexpr_cp = combine(DEA_nomet, MUTEX_nomet, PATH_cp, DEA_met, MUTEX_metexpr),
  ## EXPRESSION CP + METEXPR + CRGs
  GEN_metexpr_cp_CRGS = combine(DEA_nomet, MUTEX_nomet, PATH_cp, DEA_met, MUTEX_metexpr, PATH_crg),
  ## EXPRESSION CP + METEXPR + ATAC: 2
  GEN_metexpr_cp_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_cp, DEA_met, MUTEX_metexpr, ATAC),
  
  ## EXPRESSION CP + FULL EPI
  GEN_EPI_core_cp = combine(DEA_nomet, MUTEX_nomet, PATH_cp, DEA_met, MUTEX_met, MUTEX_metexpr, PATH_crg, ATAC),
  GEN_EPI_core_kr = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met, MUTEX_met, MUTEX_metexpr, PATH_crg, ATAC),
  
  GEN_expr_kr = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr),
  ## EXPR KR + 1EPI: 4
  GEN_expr_kr_DEAmet = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, DEA_met),
  GEN_expr_kr_MUTEXmet = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, MUTEX_met),
  GEN_expr_kr_CRGS = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, PATH_crg),
  GEN_expr_kr_ATAC = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, ATAC),
  
  ## EXPRESSION KR + METexpr
  GEN_metexpr_kr = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met, MUTEX_metexpr),
  ## EXPRESSION KR + METEXPR + CRGs
  GEN_metexpr_kr_CRGS = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met, MUTEX_metexpr, PATH_crg),
  ## EXPRESSION KR + METEXPR + ATAC: 2
  GEN_metexpr_kr_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met, MUTEX_metexpr, ATAC),
  
  ## EXPRESSION KR + FULL EPI
  GEN_EPI_core_kr = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met, MUTEX_met, MUTEX_metexpr, PATH_crg, ATAC),
  
  
  ## BASELINE + COEXPR
  GEN_coexpr_cp = combine(DEA_nomet, MUTEX_nomet, PATH_cp, COEXPR),
  
  ## COEXPR CP + 1EPI: 4
  GEN_coexpr_cp_DEAmet = combine(DEA_nomet, MUTEX_nomet, PATH_cp, COEXPR, DEA_met),
  GEN_coexpr_cp_MUTEXmet = combine(DEA_nomet, MUTEX_nomet, PATH_cp, COEXPR, MUTEX_met),
  GEN_coexpr_cp_CRGS = combine(DEA_nomet, MUTEX_nomet, PATH_cp, COEXPR, PATH_crg),
  GEN_coexpr_cp_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_cp, COEXPR, ATAC),
  
  ## COEXPR CP + full EPI
  GEN_EPI_global_cp = combine(DEA_nomet, MUTEX_nomet, PATH_cp, DEA_met, MUTEX_met, MUTEX_metexpr, PATH_crg, ATAC, COEXPR),
  
  ## BASELINE KR + COEXPR
  GEN_coexpr_kr = combine(DEA_nomet, MUTEX_nomet, PATH_kr, COEXPR),
  
  ## COEXPR KR + 1EPI: 4
  GEN_coexpr_kr_DEAmet = combine(DEA_nomet, MUTEX_nomet, PATH_kr, COEXPR, DEA_met),
  GEN_coexpr_kr_MUTEXmet = combine(DEA_nomet, MUTEX_nomet, PATH_kr, COEXPR, MUTEX_met),
  GEN_coexpr_kr_CRGS = combine(DEA_nomet, MUTEX_nomet, PATH_kr, COEXPR, PATH_crg),
  GEN_coexpr_kr_ATAC = combine(DEA_nomet, MUTEX_nomet, PATH_kr, COEXPR, ATAC),
  
  ## COEXPR KR + full EPI
  GEN_EPI_global_kr = combine(DEA_nomet, MUTEX_nomet, PATH_kr, DEA_met, MUTEX_met, MUTEX_metexpr, PATH_crg, ATAC, COEXPR),
  
  
  ## EXPRESSION CP + COEXPR
  GEN_expr_cp_coexpr = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, COEXPR),
  
  ## CP EXPR + COEXPR + 1EPI: 4
  GEN_cp_expr_coexpr_DEAmet = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, COEXPR, DEA_met),
  GEN_cp_expr_coexpr_MUTEXmet = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, COEXPR, MUTEX_met),
  GEN_cp_expr_coexpr_CRGS = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, COEXPR, PATH_crg),
  GEN_cp_expr_coexpr_ATAC = combine(DEA_nomet, MUTEX_no_metexpr, PATH_cp, COEXPR, ATAC),
  
  ## EXPRESSION KR + COEXPR
  GEN_expr_kr_coexpr = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, COEXPR),
  
  ## KR + EXPR + COEXPR + 1EPI: 4
  GEN_kr_expr_coexpr_DEAmet = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, COEXPR, DEA_met),
  GEN_kr_expr_coexpr_MUTEXmet = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, COEXPR, MUTEX_met),
  GEN_kr_expr_coexpr_CRGS = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, COEXPR, PATH_crg),
  GEN_kr_expr_coexpr_ATAC = combine(DEA_nomet, MUTEX_no_metexpr, PATH_kr, COEXPR, ATAC),
  
  
  
  ## METHYLATION: 4
  GEN_nomet = combine(DEA_nomet, MUTEX_nomet),
  GEN_no_metexpr = combine(DEA_nomet, MUTEX_no_metexpr),
  EPI_met = combine(DEA_met, MUTEX_met),
  EPI_metexpr = combine(DEA_met, MUTEX_metexpr),
  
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

label_map <- c(GEN_basic_cp = "Genomic baseline\n(GEN)",
               GEN_basic_kr = "Genomic baseline\n(GEN)",
               
               GEN_coexpr_cp = "GEN\n+\ncoexpr",
               GEN_coexpr_kr = "GEN\n+\ncoexpr",
               GEN_expr_cp = "GEN\n+\nexpr",
               GEN_expr_kr = "GEN\n+\nexpr",
               GEN_expr_cp_coexpr = "GEN\n+\nexpr + coexpr",
               GEN_expr_kr_coexpr = "GEN\n+\nexpr + coexpr",
               
               
               GEN_basic_cp_DEAmet  = "GEN\n+\nDEA-met",
               GEN_basic_cp_MUTEXmet = "GEN\n+\nMUTEX-met",
               GEN_basic_cp_CRGS = "GEN\n+\nCRGs",
               GEN_basic_cp_ATAC = "GEN\n+\nATAC",
               
               GEN_basic_kr_DEAmet  = "GEN\n+\nDEA-met",
               GEN_basic_kr_MUTEXmet = "GEN\n+\nMUTEX-met",
               GEN_basic_kr_CRGS = "GEN\n+\nCRGs",
               GEN_basic_kr_ATAC = "GEN\n+\nATAC",
               
               GEN_met_cp           = "GEN\n+\nMet",
               GEN_met_cp_CRGS      = "GEN\n+\nMet + CRGs",
               GEN_met_cp_ATAC      = "GEN\n+\nMet + ATAC",
               GEN_cp_CRGS_ATAC     = "GEN\n+\nCRGs + ATAC",
               GEN_EPI_basic_cp     = "GEN\n+\nMet + CRGs + ATAC\n(EPI)",
               
               GEN_met_kr           = "GEN\n+\nMet",
               GEN_met_kr_CRGS      = "GEN\n+\nMet + CRGs",
               GEN_met_kr_ATAC      = "GEN\n+\nMet + ATAC",
               GEN_kr_CRGS_ATAC     = "GEN\n+\nCRGs + ATAC",
               GEN_EPI_basic_kr     = "GEN\n+\nMet + CRGs + ATAC\n(EPI)",
               
               GEN_expr_cp_DEAmet   = "GEN + expr\n+\nDEA-met",
               GEN_expr_cp_MUTEXmet = "GEN + expr\n+\nMUTEX-met",
               GEN_expr_cp_CRGS     = "GEN + expr\n+\nCRGs",
               GEN_expr_cp_ATAC     = "GEN + expr\n+\nATAC",
               
               GEN_expr_kr_DEAmet   = "GEN + expr\n+\nDEA-met",
               GEN_expr_kr_MUTEXmet = "GEN + expr\n+\nMUTEX-met",
               GEN_expr_kr_CRGS     = "GEN + expr\n+\nCRGs",
               GEN_expr_kr_ATAC     = "GEN + expr\n+\nATAC",
               
               ## METEXPR
               GEN_metexpr_cp = "GEN\n+\nMet + expr",
               GEN_metexpr_kr = "GEN\n+\nMet + expr",
               
               GEN_metexpr_cp_CRGS = "GEN + Met + expr\n+\nCRGs",
               GEN_metexpr_cp_ATAC = "GEN + Met + expr\n+\nATAC",
               
               GEN_metexpr_kr_CRGS = "GEN + Met + expr\n+\nCRGs",
               GEN_metexpr_kr_ATAC = "GEN + Met + expr\n+\nATAC",
               
               
               GEN_coexpr_cp_DEAmet = "GEN + coexpr\n+\nDEA-met",
               GEN_coexpr_cp_MUTEXmet = "GEN + coexpr\n+\nMUTEX-met",
               GEN_coexpr_cp_CRGS = "GEN + coexpr\n+\nCRGs",
               GEN_coexpr_cp_ATAC = "GEN + coexpr\n+\nATAC",
               
               GEN_coexpr_kr_DEAmet = "GEN + coexpr\n+\nDEA-met",
               GEN_coexpr_kr_MUTEXmet = "GEN + coexpr\n+\nMUTEX-met",
               GEN_coexpr_kr_CRGS = "GEN + coexpr\n+\nCRGs",
               GEN_coexpr_kr_ATAC = "GEN + coexpr\n+\nATAC",
               
               EPI_basic         = "Epigenomic baseline (EPI)",
               EPI_expr          = "EPI\n+\nexpr",
               EPI_coexpr        = "EPI\n+\ncoexpr",
               EPI_expr_coexpr   = "EPI\n+\nexpr + coexpr",
               EPI_full          = "Full epigenomic",
               
               GEN_EPI_core_cp = "GEN\n+\nEPI + expr",
               GEN_EPI_core_kr = "GEN\n+\nEPI + expr",
               
               GEN_EPI_global_cp = "GEN\n+\nEPI + expr + coexpr",
               GEN_EPI_global_kr = "GEN\n+\nEPI + expr + coexpr",               
               
               GEN_nomet = "Only\ngenomic",
               GEN_no_metexpr = "Genomic + expr",
               GEN_mutex_no_metexpr = "Only\nExpression MUTEX",
               EPI_met = "Only\nmethylation",
               EPI_metexpr = "Met + expr",
               EPI_mutex_metexpr = "Only\nMethylation MUTEX",
               EPI_crgs = "Only CRGs"
)

label_map_short <- c(
  GEN_basic_cp = "Baseline",
  GEN_basic_kr = "Baseline",
  
  GEN_basic_cp_DEAmet = "DEA-met",
  GEN_basic_kr_DEAmet = "DEA-met",
  
  GEN_basic_cp_MUTEXmet = "MUTEX-met",
  GEN_basic_kr_MUTEXmet = "MUTEX-met",
  
  GEN_met_cp = "Methylation",
  GEN_met_kr = "Methylation",
  
  GEN_basic_cp_CRGS = "CRGs",
  GEN_basic_kr_CRGS = "CRGs",
  
  GEN_basic_cp_ATAC = "ATAC",
  GEN_basic_kr_ATAC = "ATAC",
  
  GEN_met_cp_CRGS = "Met + CRGs",
  GEN_met_kr_CRGS = "Met + CRGs",
  
  GEN_met_cp_ATAC = "Met + ATAC",
  GEN_met_kr_ATAC = "Met + ATAC",
  
  GEN_cp_CRGS_ATAC = "CRGs + ATAC",
  GEN_kr_CRGS_ATAC = "CRGs + ATAC",
  
  GEN_expr_cp = "Expression",
  GEN_expr_kr = "Expression",
  
  GEN_coexpr_cp = "Coexpression",
  GEN_coexpr_kr = "Coexpression",
  
  GEN_expr_cp_DEAmet = "Expr + DEA-met",
  GEN_expr_kr_DEAmet = "Expr + DEA-met",
  
  GEN_expr_cp_MUTEXmet = "Expr + MUTEX-met",
  GEN_expr_kr_MUTEXmet = "Expr + MUTEX-met",
  
  GEN_expr_cp_CRGS = "Expr + CRGs",
  GEN_expr_kr_CRGS = "Expr + CRGs",
  
  GEN_expr_cp_ATAC = "Expr + ATAC",
  GEN_expr_kr_ATAC = "Expr + ATAC",
  
  GEN_metexpr_cp = "Expr + Met",
  GEN_metexpr_kr = "Expr + Met",
  
  GEN_metexpr_cp_CRGS = "Expr + Met + CRGs",
  GEN_metexpr_kr_CRGS = "Expr + Met + CRGs",
  
  GEN_metexpr_cp_ATAC = "Expr + Met + ATAC",
  GEN_metexpr_kr_ATAC = "Expr + Met + ATAC",
  
  GEN_coexpr_cp_DEAmet = "Coexpr + DEA-met",
  GEN_coexpr_kr_DEAmet = "Coexpr + DEA-met",
  
  GEN_coexpr_cp_MUTEXmet = "Coexpr + MUTEX-met",
  GEN_coexpr_kr_MUTEXmet = "Coexpr + MUTEX-met",
  
  GEN_coexpr_cp_CRGS = "Coexpr + CRGs",
  GEN_coexpr_kr_CRGS = "Coexpr + CRGs",
  
  GEN_coexpr_cp_ATAC = "Coexpr + ATAC",
  GEN_coexpr_kr_ATAC = "Coexpr + ATAC",
  
  GEN_EPI_basic_cp = "Full EPI",
  GEN_EPI_basic_kr = "Full EPI",
  
  GEN_EPI_core_cp = "Full EPI + Expr",
  GEN_EPI_core_kr = "Full EPI + Expr",
  
  GEN_EPI_global_cp = "Full EPI + Expr + Coexpr",
  GEN_EPI_global_kr = "Full EPI + Expr + Coexpr"
)




cp_progressive <- c("GEN_basic_cp",
                    "GEN_met_cp", "GEN_met_cp_CRGS", "GEN_met_cp_ATAC", "GEN_cp_CRGS_ATAC", "GEN_EPI_basic_cp")

cp_methylation_progressive <- c("GEN_basic_cp",
                                "GEN_met_cp", "GEN_met_cp_CRGS", "GEN_EPI_basic_cp")

cp_regulation_progressive <- c("GEN_basic_cp",
                               "GEN_basic_cp_CRGS", "GEN_cp_CRGS_ATAC", "GEN_EPI_basic_cp")

kr_progressive <- c("GEN_basic_kr",
                    "GEN_met_kr", "GEN_met_kr_CRGS", "GEN_met_kr_ATAC", "GEN_kr_CRGS_ATAC", "GEN_EPI_basic_kr")

kr_methylation_progressive <- c("GEN_basic_kr",
                                "GEN_met_kr", "GEN_met_kr_CRGS", "GEN_EPI_basic_kr")

kr_regulation_progressive <- c("GEN_basic_kr",
                               "GEN_basic_kr_CRGS", "GEN_kr_CRGS_ATAC", "GEN_EPI_basic_kr")

cp_expr_progressive <- c("GEN_basic_cp", "GEN_expr_cp",
                         "GEN_expr_cp_DEAmet", "GEN_expr_cp_MUTEXmet", "GEN_expr_cp_CRGS", "GEN_expr_cp_ATAC",
                         "GEN_metexpr_cp", "GEN_metexpr_cp_CRGS", "GEN_metexpr_cp_ATAC", "GEN_EPI_core_cp")

kr_expr_progressive <- c("GEN_basic_kr", "GEN_expr_kr",
                         "GEN_expr_kr_DEAmet", "GEN_expr_kr_MUTEXmet", "GEN_expr_kr_CRGS", "GEN_expr_kr_ATAC",
                         "GEN_metexpr_kr", "GEN_metexpr_kr_CRGS", "GEN_metexpr_kr_ATAC", "GEN_EPI_core_kr")


cp_coexpr_progressive <- c("GEN_basic_cp", "GEN_coexpr_cp", "GEN_coexpr_cp_DEAmet", "GEN_coexpr_cp_MUTEXmet", 
                           "GEN_coexpr_cp_CRGS", "GEN_coexpr_cp_ATAC", "GEN_EPI_global_cp")

kr_coexpr_progressive <- c("GEN_basic_kr", "GEN_coexpr_kr", "GEN_coexpr_kr_DEAmet", "GEN_coexpr_kr_MUTEXmet",
                           "GEN_coexpr_kr_CRGS", "GEN_coexpr_kr_ATAC", "GEN_EPI_global_kr")




prog_compare <- c("Baseline", "Met", "Met+CRGs", "Met+ATAC", "CRGs+ATAC", "Full EPI")

prog_both <- rbindlist(list(
  summary_dt_noweights[FeatureModel %in% cp_progressive][, Comparison := prog_compare[match(FeatureModel, cp_progressive)]
  ][, Pathway := "CP"],
  summary_dt_noweights[FeatureModel %in% kr_progressive][, Comparison := prog_compare[match(FeatureModel, kr_progressive)]
  ][, Pathway := "KR"] ))

ggplot(prog_both, aes(factor(Comparison, levels = c("Baseline", "Met", "Met+CRGs", "Met+ATAC", "CRGs+ATAC", "Full EPI")),
                      PR_AUC_mean, colour = Learner, shape = Pathway, linetype = Pathway,
                      group = interaction(Learner, Pathway))) +
  geom_line() +
  geom_point(size = 3) +
  facet_wrap(~DSM) +
  scale_color_manual(values = learner_colors)

expr_compare <- c("Baseline", "Expr", "DEA-met", "MUTEX-met", "CRGs", "ATAC",
                  "Met+Expr", "Met+Expr+CRGs", "Met+Expr+ATAC", "Full EPI")

expr_both <- rbindlist(list(
  summary_dt_noweights[FeatureModel %in% cp_expr_progressive][, Comparison := expr_compare[match(FeatureModel, cp_expr_progressive)]
  ][, Pathway := "CP"],
  summary_dt_noweights[FeatureModel %in% kr_expr_progressive][, Comparison := expr_compare[match(FeatureModel, kr_expr_progressive)]
  ][, Pathway := "KR"] ))


ggplot(expr_both, aes(x = factor(Comparison, levels = c("Baseline", "Expr", "DEA-met", "MUTEX-met", "CRGs", "ATAC",
                                                        "Met+Expr", "Met+Expr+CRGs", "Met+Expr+ATAC", "Full EPI")),
                      y = PR_AUC_mean, color = Learner, shape = Pathway, linetype = Pathway,
                      group = interaction(Learner, Pathway))) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  facet_wrap(~DSM) +
  scale_color_manual(values = learner_colors) +
  theme_sl()

coexpr_compare <- c("Baseline", "Coexpr", "DEA-met", "MUTEX-met", "CRGs", "ATAC", "Global EPI")

coexpr_both <- rbindlist(list(
  summary_dt_noweights[FeatureModel %in% cp_coexpr_progressive][, Comparison := coexpr_compare[match(FeatureModel, cp_coexpr_progressive)]
  ][, Pathway := "CP"],
  summary_dt_noweights[FeatureModel %in% kr_coexpr_progressive][, Comparison := coexpr_compare[match(FeatureModel, kr_coexpr_progressive)]
  ][, Pathway := "KR"] ))


ggplot(coexpr_both, aes(x = factor(Comparison, levels =c("Baseline", "Coexpr", "DEA-met", "MUTEX-met",
                                                         "CRGs", "ATAC", "Global EPI")),
                        y = PR_AUC_mean, color = Learner, shape = Pathway, linetype = Pathway,
                        group = interaction(Learner, Pathway))) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  facet_wrap(~DSM) +
  scale_color_manual(values = learner_colors) +
  theme_sl()




cpkr_summary <- rbindlist(list(
  summary_dt_noweights[FeatureModel %in% c("GEN_basic_cp", "GEN_met_cp", "GEN_EPI_basic_cp", "GEN_EPI_core_cp", "GEN_EPI_global_cp")
                       ][,
                         Stage := c("Baseline", "Met", "Basic EPI", "Core EPI", "Global EPI")[
                           match(FeatureModel, c("GEN_basic_cp", "GEN_met_cp", "GEN_EPI_basic_cp", "GEN_EPI_core_cp",
                                                 "GEN_EPI_global_cp"))]][ , Pathway := "CP"],
  
  summary_dt_noweights[
    FeatureModel %in% c(
      "GEN_basic_kr",
      "GEN_met_kr",
      "GEN_EPI_basic_kr",
      "GEN_EPI_core_kr",
      "GEN_EPI_global_kr"
    ) 
  ][
    ,
    Stage := c(
      "Baseline",
      "Met",
      "Basic EPI",
      "Core EPI",
      "Global EPI"
    )[match(
      FeatureModel,
      c(
        "GEN_basic_kr",
        "GEN_met_kr",
        "GEN_EPI_basic_kr",
        "GEN_EPI_core_kr",
        "GEN_EPI_global_kr"
      )
    )]
  ][
    ,
    Pathway := "KR"
  ]
  
))


ggplot(cpkr_summary, aes(Stage, PR_AUC_mean, colour = Learner, linetype = Pathway, shape = Pathway,
                         group = interaction(Learner, Pathway))) +
  geom_line() +
  geom_point(size = 3) +
  facet_wrap(~DSM) +
  scale_color_manual(values = learner_colors) +
  theme_sl()



epi_heat <- summary_dt_noweights[Approach %in% c("EPIGEN", "EPIVALUE")]
epi_heat[, Category := fcase(grepl("^EPI_", FeatureModel), "Pure epigenomic",
                             grepl("basic_cp|basic_kr", FeatureModel), "Genomic baseline",
                             grepl("DEAmet|MUTEXmet|CRGS|ATAC", FeatureModel), "Single additions",
                             grepl("metexpr|expr", FeatureModel), "Expression",
                             grepl("coexpr", FeatureModel), "Coexpression",
                             grepl("EPI_global|EPI_core|EPI_basic", FeatureModel), "Integrated EPI")]

epi_heat[, DSM_Learner := factor(paste(DSM, Learner, sep = "\n"),
                                 levels = c("DSM1\nEN", "DSM1\nRF", "DSM1\nXGB",
                                            "DSM2\nEN", "DSM2\nRF", "DSM2\nXGB",
                                            "DSM3\nEN", "DSM3\nRF", "DSM3\nXGB"))]

ggplot(epi_heat, aes(DSM_Learner, FeatureModel, fill = PR_AUC_mean)) +
  geom_tile(colour = "white") +
  facet_grid(Category ~ ., scales = "free_y", space = "free_y") +
  scale_fill_viridis_c(option = "magma", begin = 0.15, end = 0.9, name = "PR-AUC") +
  theme_sl()


ggplot(epi_heat, aes(DSM, factor(FeatureModel, levels = rev(epi_heat[order(PR_AUC_mean)]$FeatureModel)),
                     fill = PR_AUC_mean)) +
  geom_tile(color = "white") +
  facet_grid(Category ~ ., scales = "free_y", space = "free_y") +
  scale_fill_viridis_c(option = "magma", begin = 0.15, end = 0.9, name = "PR-AUC") +
  theme_sl()












p_cp_single <- plot_progression(cp_single, "Single epigenomic additions (CP)")
p_kr_single <- plot_progression(kr_single, "Single epigenomic additions (KR)")

p_cp_prog <- plot_progression(cp_progressive, "Progressive epigenomic integration (CP)")
p_kr_prog <- plot_progression(kr_progressive, "Progressive epigenomic integration (KR)")

p_cp_met <- plot_progression(cp_methylation_progressive, "Methylation progression (CP)")
p_kr_met <- plot_progression(kr_methylation_progressive, "Methylation progression (KR)")

p_cp_reg <- plot_progression(cp_regulation_progressive, "CRGs/ATAC progression (CP)")
p_kr_reg <- plot_progression(kr_regulation_progressive, "CRGs/ATAC progression (KR)")

p_cp_expr <- plot_progression(cp_expr_progressive, "Expression progression (CP)")
p_kr_expr <- plot_progression(kr_expr_progressive, "Expression progression (KR)")

p_cp_coexpr <- plot_progression(cp_coexpr_progressive, "Coexpression progression (CP)")
p_kr_coexpr <- plot_progression(kr_coexpr_progressive, "Coexpression progression (KR)")



p_omics <- plot_progression(omics_only, "Omics")


(p_cp_single / p_kr_single)
(p_cp_prog / p_kr_prog)
(p_cp_met / p_kr_met)
(p_cp_reg / p_kr_reg)
(p_cp_expr / p_kr_expr)
(p_cp_coexpr / p_kr_coexpr)


feat_plot <- summary_dt[Weight == "notW", .SD[which.max(PR_AUC_mean)], by = .(FeatureModel)]

ggplot(feat_plot, aes(TotalFeatures, PR_AUC_mean, colour = Approach)) +
  geom_point(size = 3) +
  scale_color_manual(values = approach_colors) +
  theme_sl()

# cpkr <- data.table(CP = c("GEN_basic_cp", "GEN_met_cp", "GEN_EPI_basic_cp"),
#                    KR = c("GEN_basic_kr", "GEN_met_kr", "GEN_EPI_basic_kr"))
# 
# cpkr <- c("GEN_basic_cp", "GEN_basic_kr", "GEN_met_cp", "GEN_met_kr", "GEN_EPI_basic_cp", "GEN_EPI_basic_kr",
#           "GEN_EPI_core_cp", "GEN_EPI_core_kr", "GEN_EPI_global_cp", "GEN_EPI_global_kr")
# 
# 
# plot_progression(cpkr, "CP versus KR", metric = "PR_AUC_mean")



p_cp_delta <- plot_single_additions(cp_single)
p_kr_delta <- plot_single_additions(kr_single)


ggplot(
  summary_dt[
    FeatureModel %in% omics_only &
      Weight == "notW"
  ],
  aes(
    factor(
      FeatureModel,
      levels = omics_only
    ),
    PR_AUC_mean,
    fill = Learner
  )
) +
  geom_boxplot() +
  coord_flip() +
  facet_wrap(~DSM)


epi_models <- c(
  names(epigen_models),
  names(epivalue_models)
)

heat_dt <- summary_dt[
  FeatureModel %in% epi_models &
    Weight == "notW"
]

ggplot(
  heat_dt,
  aes(
    DSM,
    factor(
      FeatureModel,
      levels = rev(
        heat_dt[
          order(PR_AUC_mean)
        ]$FeatureModel
      )
    ),
    fill = PR_AUC_mean
  )
) +
  geom_tile(color = "white") +
  scale_fill_viridis_c() +
  theme_bw()


ggplot(
  summary_dt[
    Weight == "notW"
  ],
  aes(
    TotalFeatures,
    PR_AUC_mean,
    colour = Approach
  )
) +
  geom_point(size = 2) +
  geom_smooth(se = FALSE)



ggplot(
  summary_dt[
    Weight == "notW"
  ],
  aes(
    TotalFeatures,
    PR_AUC_mean,
    colour = Approach
  )
) +
  geom_point()


heat_dt <- summary_dt[
  Weight == "notW",
  .SD[which.max(PR_AUC_mean)],
  by = .(DSM, FeatureModel)
]





epi_only <- summary_dt[
  FeatureModel %in% c(
    "GEN_basic_cp",
    "GEN_basic_kr",
    "EPI_basic",
    "EPI_expr",
    "EPI_coexpr",
    "EPI_expr_coexpr",
    "EPI_full"
  ) &
    Weight == "notW"
]


epi_only[
  FeatureModel %in% c("GEN_basic_cp", "GEN_basic_kr"),
  Pathway := fifelse(
    FeatureModel == "GEN_basic_cp",
    "CP",
    "KR"
  )
]

epi_only[
  grepl("^EPI_", FeatureModel),
  Pathway := "EPI"
]


epi_only[
  ,
  Comparison := c(
    "GEN baseline",
    "GEN baseline",
    "EPI baseline",
    "EPI + expr",
    "EPI + coexpr",
    "EPI + expr + coexpr",
    "Full EPI"
  )[match(
    FeatureModel,
    c(
      "GEN_basic_cp",
      "GEN_basic_kr",
      "EPI_basic",
      "EPI_expr",
      "EPI_coexpr",
      "EPI_expr_coexpr",
      "EPI_full"
    )
  )]
]


ggplot(
  epi_only,
  aes(
    x = factor(
      Comparison,
      levels = c(
        "GEN baseline",
        "EPI baseline",
        "EPI + expr",
        "EPI + coexpr",
        "EPI + expr + coexpr",
        "Full EPI"
      )
    ),
    y = PR_AUC_mean,
    colour = Learner,
    shape = Pathway,
    linetype = Pathway,
    group = interaction(Learner, Pathway)
  )
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  facet_wrap(~DSM) +
  scale_color_manual(values = learner_colors) +
  scale_shape_manual(
    values = c(
      CP = 16,
      KR = 17,
      EPI = 15
    )
  ) +
  theme_sl()


gen_pathway <- c(
  "GEN_mutex_no_metexpr",  # only MUTEX
  "GEN_no_metexpr",        # MUTEX + DEA
  "GEN_nomet",             # genomic baseline
  "GEN_basic_cp",          # + CP
  "GEN_basic_kr"           # + KR
)


gen_pathway_dt <- summary_dt[
  FeatureModel %in% gen_pathway &
    Weight == "notW"
]

gen_pathway_dt[, Comparison := factor(
  FeatureModel,
  levels = gen_pathway,
  labels = c(
    "MUTEX only",
    "DEA + expr MUTEX",
    "DEA + genomic MUTEX",
    "GEN + CP",
    "GEN + KR"
  )
)]

ggplot(
  gen_pathway_dt,
  aes(
    Comparison,
    PR_AUC_mean,
    colour = Learner,
    group = Learner
  )
) +
  geom_line() +
  geom_point(size = 3) +
  facet_wrap(~DSM) +
  scale_color_manual(values = learner_colors) +
  theme_sl()



top_heat <- copy(heat_roc_dt)

top_heat <- top_heat[
  order(-ROC_AUC_mean)
][1:30]



ggplot(
  top_heat,
  aes(
    DSM,
    factor(
      label_map[FeatureModel],
      levels = rev(label_map[top_heat$FeatureModel])
    ),
    fill = ROC_AUC_mean
  )
) +
  geom_tile(color = "white") +
  geom_text(
    aes(label = sprintf("%.3f", ROC_AUC_mean)),
    size = 3
  ) +
  scale_fill_viridis_c(
    option = "plasma",
    name = "ROC-AUC"
  ) +
  theme_sl() +
  theme(
    axis.title = element_blank(),
    legend.position = "right"
  )













cp_dt <- summary_dt[FeatureModel %in% cp_single]

ggplot(cp_dt, aes(factor(label_map_short[FeatureModel],
                         levels = c("Baseline", "DEA-met", "MUTEX-met", "Methylation", "CRGs", "ATAC")),
                  PR_AUC_mean, colour = Learner, group = Learner)) +
  geom_line() +
  geom_point(size = 3) +
  facet_wrap(~DSM) +
  scale_color_manual(values = learner_table_colors)

prog_dt <- summary_dt[FeatureModel %in% cp_progressive]

ggplot(prog_dt, aes(factor(label_map_short[FeatureModel], levels = label_map_short[cp_progressive]),
                    PR_AUC_mean, colour = Learner, group = Learner)) +
  geom_line() +
  geom_point(size = 3) +
  facet_wrap(~DSM) +
  scale_color_manual(values = learner_table_colors)






single_cp_dt <- summary_dt[FeatureModel %in% c(cp_single)]

ggplot(single_cp_dt, aes(FeatureModel, PR_AUC_mean, fill = Learner, color = Learner)) +
  geom_point(size = 3) +
  geom_line(aes(group = Learner), alpha = 0.5) +
  facet_wrap(~ DSM, scales = "free_y") +
  scale_color_manual(values = learner_table_colors) +
  theme_sl()


single_kr_dt <- summary_dt[FeatureModel %in% c(kr_single)]

ggplot(single_kr_dt, aes(FeatureModel, PR_AUC_mean, color = Learner)) +
  geom_point(size = 3) +
  geom_line(aes(group = Learner), alpha = 0.5) +
  facet_wrap(~ DSM, scales = "free_y") +
  scale_color_manual(values = learner_table_colors) +
  theme_sl()


single_dt <- summary_dt[FeatureModel %in% c(cp_single, kr_single)]

ggplot(single_dt, aes(FeatureModel, PR_AUC_mean, color = Learner)) +
  geom_point(size = 3) +
  geom_line(aes(group = Learner), alpha = 0.5) +
  facet_wrap(~ DSM, scales = "free_y") +
  scale_color_manual(values = learner_table_colors) +
  theme_sl()




cpkr_dt <- summary_dt[FeatureModel %in% c("GEN_basic_cp", "GEN_basic_kr", "GEN_met_cp",
                                          "GEN_met_kr", "GEN_EPI_basic_cp", "GEN_EPI_basic_kr")]


cpkr_dt[grepl("_cp$", FeatureModel), Backbone := "CP"]
cpkr_dt[grepl("_kr$", FeatureModel), Backbone := "KR"]

ggplot(cpkr_dt, aes(FeatureModel, PR_AUC_mean, colour = Learner, shape = Backbone)) +
  geom_point(size = 3) +
  facet_wrap(~DSM) +
  scale_color_manual(values = learner_table_colors) +
  theme_sl()










comparison_catalog <- rbindlist(list(
  
  data.table(
    FeatureModel = cp_single,
    Comparison = "CP_single"
  ),
  
  data.table(
    FeatureModel = kr_single,
    Comparison = "KR_single"
  ),
  
  data.table(
    FeatureModel = cp_progressive,
    Comparison = "CP_progressive"
  ),
  
  data.table(
    FeatureModel = kr_progressive,
    Comparison = "KR_progressive"
  ),
  
  data.table(
    FeatureModel = cp_expr_progressive,
    Comparison = "CP_expression"
  ),
  
  data.table(
    FeatureModel = kr_expr_progressive,
    Comparison = "KR_expression"
  ),
  
  data.table(
    FeatureModel = cp_coexpr_progressive,
    Comparison = "CP_coexpression"
  ),
  
  data.table(
    FeatureModel = kr_coexpr_progressive,
    Comparison = "KR_coexpression"
  ),
  
  data.table(
    FeatureModel = omics_only,
    Comparison = "Omics_only"
  )
  
))


plot_dt <- merge(
  summary_dt,
  comparison_catalog,
  by = "FeatureModel"
)

heat_dt <- plot_dt[
  Weight == "notW",
  .(
    Score = mean(PR_AUC_mean)
  ),
  by = .(
    Comparison,
    FeatureModel,
    Learner
  )
]

ggplot(
  heat_dt,
  aes(
    Learner,
    factor(FeatureModel,
           levels = rev(unique(FeatureModel))),
    fill = Score
  )
) +
  geom_tile(color = "white") +
  facet_wrap(~ Comparison, scales = "free_y") +
  scale_fill_viridis_c() +
  theme_classic()




progression_catalog <- data.table(
  FeatureModel = c(
    "GEN_basic_cp",
    "GEN_basic_cp_DEAmet",
    "GEN_basic_cp_MUTEXmet",
    "GEN_basic_cp_CRGS",
    "GEN_basic_cp_ATAC",
    "GEN_met_cp",
    "GEN_met_cp_CRGS",
    "GEN_met_cp_ATAC",
    "GEN_EPI_basic_cp"
  ),
  Step = c(
    "Baseline",
    "+DEAmet",
    "+MUTEXmet",
    "+CRGS",
    "+ATAC",
    "+MET",
    "+MET+CRGS",
    "+MET+ATAC",
    "Full EPI"
  )
)



ggplot(dt, aes(Step, DeltaROC)) +
  geom_boxplot() +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  coord_flip()





dt <- summary_dt[FeatureModel %in% cp_single & Learner == "RF"]
dt[, Model := factor(FeatureModel, levels = cp_single)]

ggplot(dt, aes(Model, ROC_AUC_mean)) +
  geom_boxplot() +
  coord_flip()


baseline <- dt[FeatureModel == "GEN_basic_cp", .(Cancer, DSM, Learner, baseline = ROC_AUC_mean)]
dt <- merge(dt, baseline, by = c("Cancer","DSM","Learner"))
dt[, DeltaROC := ROC_AUC_mean - baseline]





ggplot(dt, aes(Model, ROC_AUC_mean, group = Cancer, colour = Cancer)) +
  geom_line(alpha = .3) +
  geom_point() +
  stat_summary(aes(group = 1), fun = median, geom = "line", linewidth = 1.5, colour = "black")


omics_only <- c("GEN_nomet", "GEN_no_metexpr", "EPI_met", "EPI_metexpr", "EPI_crgs")

ggplot(summary_dt[FeatureModel %in% omics_only], aes(FeatureModel, ROC_AUC_mean)) +
  geom_boxplot() +
  coord_flip()








epigen_basics <- summary_dt_noweights[FeatureModel %in% c("GEN_basic_cp", "GEN_basic_kr", "GEN_coexpr_cp",
                                                          "GEN_coexpr_kr", "EPI_basic", "EPI_coexpr")]









best_per_model <- summary_dt_noweights[, .SD[which.max(PR_AUC_mean)], by = .(DSM, FeatureModel, Learner)]
top_models <- best_per_model[order(-PR_AUC_mean), head(.SD, 15), by = DSM]
# top_models <- summary_dt[, .SD[order(-PR_AUC_mean)][1:10], by = DSM]

top_plot_dt <- rbindlist(list(
  top_models[, .(DSM, Approach, FeatureModel, Learner, Weight, value = PR_AUC_mean, Metric = "PR-AUC")],
  top_models[, .(DSM, Approach, FeatureModel, Learner, Weight, value = ROC_AUC_mean, Metric = "ROC-AUC")]))

# top_plot_dt[, ModelShort := gsub("_", "\n", ModelW)]
# top_plot_dt[, ModelShort := substr(ModelShort, 1, 30)]
top_plot_dt <- unique(top_plot_dt)
top_plot_dt <- top_plot_dt[order(DSM, Metric, value)]

### PLOT
ggplot(top_plot_dt, aes(reorder(FeatureModel, value), value, fill = Learner)) +
  geom_col() +
  coord_flip() +
  facet_grid(DSM ~ Metric, scales = "free_y") +
  scale_fill_manual(values = learner_table_colors) +
  theme_sl() +
  theme(strip.text = element_text(face = "bold", size = 14),
        legend.position = "top") +
  labs(title = "Top-performing models by DSM",
       x = NULL, y = "Score")

# ggarrange(
#   
#   ggplot(summary_dt_noweights_dsm1,
#        aes(x = Learner, y = FeatureModel, fill = PR_AUC_mean)) +
#   facet_grid(. ~ DSM) +
#   geom_tile(color = "white", linewidth = 0.25) +
#   scale_fill_gradient2(low = "#3B0F70", mid = "grey95", high = "#0F9D8C",
#                        midpoint = mean(summary_dt_noweights_dsm1$PR_AUC_mean, na.rm = TRUE),
#                        name = "PR AUC") +
#   theme_classic(base_size = 13) +
#   theme(
#     strip.text = element_text(face = "bold", size = 14),
#     plot.title = element_text(face = "bold")) +
#   labs(title = "PR-AUC"),
#   
#   ggplot(summary_dt_noweights_dsm3,
#          aes(x = Learner, y = FeatureModel, fill = PR_AUC_mean)) +
#     facet_grid(. ~ DSM) +
#     geom_tile(color = "white", linewidth = 0.25) +
#     scale_fill_gradient2(low = "#3B0F70", mid = "grey95", high = "#0F9D8C",
#                          midpoint = mean(summary_dt_noweights_dsm3$PR_AUC_mean, na.rm = TRUE),
#                          name = "PR AUC") +
#     theme_classic(base_size = 13) +
#     theme(strip.text = element_text(face = "bold", size = 14),
#           plot.title = element_text(face = "bold")) +
#     labs(title = "")
#   
# )


best_model_pr_dt <- summary_dt[, .SD[which.max(PR_AUC_mean)], by = .(DSM, FeatureModel)]
best_model_roc_dt <- summary_dt[, .SD[which.max(ROC_AUC_mean)], by = .(DSM, FeatureModel)]

heat_pr_dt <- copy(best_model_pr_dt)
ord_pr <- heat_pr_dt[order(PR_AUC_mean)]$FeatureModel %>% unique()

heat_pr_dt[, FeatureModel := reorder(FeatureModel, PR_AUC_mean, FUN = mean)]

ggplot(heat_pr_dt, aes(DSM, factor(FeatureModel), fill = PR_AUC_mean)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c() +
  theme_sl() 

ggplot(heat_pr_dt %>% filter(DSM == "DSM3"), aes(DSM, factor(FeatureModel, levels = ord_pr), fill = PR_AUC_mean)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c() +
  theme_sl()




top_models_pr <- best_model_pr_dt[order(-PR_AUC_mean)][, .SD[1], by = FeatureModel][1:20]

ggplot(top_models_pr, aes(reorder(FeatureModel, PR_AUC_mean), PR_AUC_mean, fill = Approach)) +
  geom_col() +
  facet_wrap(~DSM) +
  coord_flip() +
  scale_fill_manual(values = approach_colors)




heat_roc_dt <- copy(best_model_roc_dt)
ord_roc <- heat_roc_dt[order(ROC_AUC_mean)]$FeatureModel %>% unique()

ggplot(heat_roc_dt, aes(DSM, factor(FeatureModel, levels = ord_roc), fill = ROC_AUC_mean)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c() +
  theme_sl()


ggplot(heat_roc_dt %>% filter(DSM == "DSM3"), aes(DSM, factor(FeatureModel, levels = ord_pr), fill = ROC_AUC_mean)) +
  geom_tile(color = "white") +
  # scale_fill_gradient2(
  #   low = "#762A83",
  #   mid = "white",
  #   high = "#1B7837",
  #   midpoint = median(heat_roc_dt$ROC_AUC_mean)
  # ) +
  scale_fill_viridis_c() +
  theme_sl() +
  theme(legend.position = "right")


library(ggpubr)

metrics_dt <- rbindlist(list(summary_dt[, .(Approach, value = PR_AUC_mean, Metric = "PR-AUC"), by = .(DSM)],
                             summary_dt[, .(Approach, value = ROC_AUC_mean, Metric = "ROC-AUC"), by = .(DSM)]))

### PLOT
ggplot(metrics_dt, #%>% filter(DSM == "DSM1"),
       aes(x = Approach, y = value, fill = Approach)) +
  geom_boxplot(width = 0.6, outlier.shape = NA) +
  stat_summary(fun = mean, geom = "point", size = 3, color = "black") +
  facet_grid(Metric ~ DSM, scales = "free_y") +
  scale_fill_manual(values = approach_colors) +
  # stat_compare_means(method = "wilcox.test", label = "p.format") +
  theme(legend.position = "none",
        strip.text = element_text(face = "bold", size = 14),
        plot.title = element_text(face = "bold")) +
  labs(title = "Performance comparison", x = "", y = "Score")


metrics_dt_learner <- rbindlist(list(
  summary_dt[, .(Approach, Learner, value = PR_AUC_mean, Metric = "PR-AUC"), by = .(DSM)],
  summary_dt[, .(Approach, Learner, value = ROC_AUC_mean, Metric = "ROC-AUC"), by = .(DSM)]
))

### PLOT
ggplot(metrics_dt_learner, aes(x = Learner, y = value, fill = Learner)) +
  geom_boxplot(width = 0.6, outlier.shape = NA) +
  facet_grid(Metric ~ DSM, scales = "free_y") +
  scale_fill_manual(values = learner_table_colors) +
  theme(legend.position = "none",
        strip.text = element_text(face = "bold", size = 14),
        plot.title = element_text(face = "bold")) +
  labs(title = "Performance comparison", x = "", y = "Score")








m7_dt <- summary_dt[
  FeatureModel %in% c(
    "M7_ALL_M_1vs1",
    "M7_ALL_M_4vs4",
    "M7_ALL_M_sUU",
    "M7_ALL_M_sOO"
  ) &
    Weight == "notW"
]

m7_dt[, Family := factor(
  FeatureModel,
  levels = c(
    "M7_ALL_M_1vs1",
    "M7_ALL_M_4vs4",
    "M7_ALL_M_sUU",
    "M7_ALL_M_sOO"
  ),
  labels = c(
    "1vs1",
    "4vs4",
    "sUU",
    "sOO"
  )
)]


ggplot(
  m7_dt,
  aes(
    Family,
    PR_AUC_mean,
    colour = Learner
  )
) +
  geom_point(
    position = position_jitter(width = 0.1),
    size = 3
  ) +
  facet_wrap(~DSM) +
  scale_colour_manual(values = learner_colors) +
  theme_sl()


m6_delta <- copy(mutex_dt)

m6_delta[
  ,
  Baseline := min(PR_AUC_mean),
  by = .(DSM)
]

m6_delta[
  ,
  DeltaPR := PR_AUC_mean - Baseline
]



ggplot(
  m6_delta,
  aes(
    Family,
    DeltaPR,
    colour = Learner
  )
) +
  geom_point(size = 3) +
  facet_wrap(~DSM) +
  scale_colour_manual(values = learner_colors) +
  theme_sl()



featex_prog <- rbindlist(list(
  
  summary_dt[
    FeatureModel == "M0_base" &
      Weight == "notW"
  ][, Stage := "Baseline"],
  
  summary_dt[
    FeatureModel == "M4_noM" &
      Weight == "notW"
  ][, Stage := "All except MUTEX"],
  
  summary_dt[
    FeatureModel %in% c(
      "M7_ALL_M_sUU",
      "M7_ALL_M_sOO",
      "M7_ALL_M_sUO",
      "M7_ALL_M_sOU"
    ) &
      Weight == "notW"
  ][
    ,
    Stage := fifelse(
      grepl("sUU", FeatureModel), "MUTEX UU",
      fifelse(
        grepl("sOO", FeatureModel), "MUTEX OO",
        fifelse(
          grepl("sUO", FeatureModel), "MUTEX UO",
          "MUTEX OU"
        )
      )
    )
  ],
  
  summary_dt[
    Approach == "FULL" &
      Weight == "notW"
  ][, Stage := "FULL"]
  
))


stage_cols <- c(
  "Baseline"          = RawSize,
  "All except MUTEX"  = header_color,
  "MUTEX UU"          = MUTEX,
  "MUTEX OO"          = MUTEX,
  "MUTEX UO"          = MUTEX,
  "MUTEX OU"          = MUTEX,
  "FULL"              = approach_colors["FULL"]
)

ggplot(
  featex_prog,
  aes(
    factor(
      Stage,
      levels = c(
        "Baseline",
        "All except MUTEX",
        "MUTEX UU",
        "MUTEX OO",
        "MUTEX UO",
        "MUTEX OU",
        "FULL"
      )
    ),
    PR_AUC_mean,
    group = 1
  )
) +
  geom_line(
    colour = "grey60",
    linewidth = 1
  ) +
  geom_point(
    aes(colour = Stage),
    size = 4
  ) +
  facet_wrap(~DSM, ncol = 3) +
  scale_colour_manual(values = stage_cols) +
  theme_sl() +
  theme(
    legend.position = "none"
  ) +
  labs(
    x = NULL,
    y = "PR-AUC"
  )
# 
# m1_dt <- summary_dt[FeatureModel %in% c("M1_DE", "M1_P", "M1_A", "M1_C") & Weight == "notW"]
# m1_dt[, Family := factor(FeatureModel, levels = c("M1_DE", "M1_P", "M1_A", "M1_C"),
#                          labels = c("DEA", "PATH", "ATAC", "COEXPR"))]
# 
# ggplot(m1_dt, aes(Family, PR_AUC_mean, fill = Family)) +
#   geom_boxplot() +
#   facet_wrap(~DSM) +
#   scale_fill_manual(values = feat_main_cols) +
#   theme_sl()
# 
# ggplot(m1_dt, aes(Family, PR_AUC_mean, colour = Family, linetype = Weight, group = Weight)) +
#   stat_summary(fun = mean, geom = "line", linewidth = 1) +
#   stat_summary(fun = mean, geom = "point", size = 3) +
#   facet_wrap(~DSM, ncol = 3) +
#   scale_colour_manual(values = feat_main_cols) +
#   theme_sl()
# 
# mutex_dt <- summary_dt[grepl("^M6_", FeatureModel)]
# 
# ggplot(mutex_dt, aes(FeatureModel, PR_AUC_mean, fill = Weight)) +
#   geom_boxplot() +
#   coord_flip() +
#   facet_wrap(~DSM) +
#   scale_fill_manual(values = featex_RF_weights)












m7_rank <- summary_dt[grepl("^M7_", FeatureModel), .(PRAUC = mean(PR_AUC_mean)), by = .(FeatureModel, Weight)]

ggplot(m7_rank, aes(PRAUC, reorder(FeatureModel, PRAUC), fill = Weight)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = featex_RF_weights)



heat_dt <- summary_dt[grepl("^M1_|^M6_|^M7_", FeatureModel)]

ggplot(heat_dt, aes(Weight, FeatureModel, fill = PR_AUC_mean)) +
  geom_tile(color = "white") +
  facet_wrap(~DSM, ncol = 1) +
  scale_fill_viridis_c() +
  theme_sl()








weight_summary <- summary_dt[
  grepl("^M", FeatureModel),
  .(
    Mean = mean(PR_AUC_mean),
    SD = sd(PR_AUC_mean)
  ),
  by = .(DSM, Weight)
]

ggplot(
  weight_summary,
  aes(
    Weight,
    Mean,
    fill = Weight
  )
) +
  geom_col() +
  geom_errorbar(
    aes(
      ymin = Mean - SD,
      ymax = Mean + SD
    ),
    width = 0.2
  ) +
  facet_wrap(~DSM, ncol = 3) +
  scale_fill_manual(values = featex_RF_weights) +
  theme_sl()


ggplot(family_dt, aes(FeatureModel, PR_AUC_mean, fill = Learner)) +
  geom_boxplot() +
  facet_wrap(~DSM) +
  scale_fill_manual(values = learner_colors) +
  theme_sl()

ggplot(family_dt, aes(FeatureModel, PR_AUC_mean, color = Learner)) +
  geom_point(position = position_jitter(width = 0.15), size = 3) +
  facet_wrap(~DSM) +
  scale_fill_manual(values = learner_colors) +
  theme_sl()


















# summary_dt_noweights_dsm2 <- summary_dt_noweights %>% filter(DSM == "DSM2")
# 
# ggplot(summary_dt_noweights_dsm2 %>% filter(Approach != "FEATEX"),
#        aes(x = Learner, y = FeatureModel, fill = PR_AUC_mean)) +
#   geom_tile() +
#   scale_fill_gradient2(
#     low = "#3B0F70",
#     mid = "grey95",
#     high = "#0F9D8C",
#     midpoint = 0.6,
#     limits = c(0.4, 1),
#     oob = scales::squish,
#     na.value = "grey85",
#     name = "Performance"
#   ) +
#   theme_classic(base_size = 13) +
#   theme(legend.position = "none",
#         strip.text = element_text(face = "bold", size = 14),
#         plot.title = element_text(face = "bold")) +
#   labs(title = "Performance heatmap")



















epi_progress_cp <- data.table(
  FeatureModel = c("GEN_basic_cp_DEAmet",
                   "GEN_basic_cp_MUTEXmet",
                   "GEN_basic_cp_CRGS",
                   "GEN_basic_cp_ATAC",
                   "GEN_met_cp",
                   "GEN_metexpr_cp",
                   "GEN_met_cp_CRGS",
                   "GEN_metexpr_cp_CRGS",
                   "GEN_met_cp_ATAC",
                   "GEN_metexpr_cp_ATAC",
                   "GEN_cp_CRGS_ATAC",
                   "GEN_EPI_basic_cp",
                   "GEN_EPI_core_cp",
                   "GEN_EPI_global_cp"),
  Step = c("+DEA",
           "+METH_MUTEX",
           "+CRGS",
           "+ATAC",
           "+DEA+METH",
           "+DEA+METHexpr",
           "+DEA+METH+CRGS",
           "+DEA+METHexpr+CRGS",
           "+DEA+METH+ATAC",
           "+DEA+METHexpr+ATAC",
           "+CRGS+ATAC",
           "Basic EPI",
           "Core EPI",
           "Global EPI"))

roc_dt <- copy(summary_dt)


roc_dt[, Base := fifelse(
  grepl("^GEN_basic_cp", FeatureModel), "GEN_basic_cp",
  fifelse(
    grepl("^GEN_basic_kr", FeatureModel), "GEN_basic_kr",
    fifelse(
      grepl("^GEN_coexpr_cp", FeatureModel), "GEN_coexpr_cp",
      fifelse(
        grepl("^GEN_coexpr_kr", FeatureModel), "GEN_coexpr_kr",
        fifelse(
          grepl("^GEN_expr_cp", FeatureModel), "GEN_expr_cp",
          fifelse(
            grepl("^GEN_expr_kr", FeatureModel), "GEN_expr_kr",
            fifelse(
              grepl("^GEN_cp_expr_coexpr", FeatureModel),
              "GEN_cp_expr_coexpr",
              "GEN_kr_expr_coexpr"
            )
          )
        )
      )
    )
  )
)]

roc_dt[, Added := fifelse(
  grepl("DEAmet$", FeatureModel), "DEA",
  fifelse(
    grepl("MUTEXmet$", FeatureModel), "Methylation-MUTEX",
    fifelse(
      grepl("CRGS$", FeatureModel), "CRGs",
      "ATAC"
    )
  )
)]


roc_dt[, Added := factor(
  Added,
  levels = c("DEA", "Methylation-MUTEX", "CRGs", "ATAC")
)]

baseline_dt <- roc_dt[
  FeatureModel %in% c(
    "GEN_basic_cp",
    "GEN_basic_kr",
    "GEN_coexpr_cp",
    "GEN_coexpr_kr",
    "GEN_expr_cp",
    "GEN_expr_kr"
  ),
  .(Base = FeatureModel,
    BaselineAUC = ROC_AUC_mean)
]


roc_epi <- merge(
  roc_epi,
  baseline_dt,
  by = "Base"
)

roc_epi[, DeltaAUC := ROC_AUC - BaselineAUC]


ggplot(
  roc_epi,
  aes(Added, DeltaAUC, fill = Added)
) +
  geom_boxplot() +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  facet_wrap(~Base, ncol = 2) +
  labs(
    x = "Added epigenomic layer",
    y = expression(Delta*" ROC-AUC")
  ) +
  theme_bw()


progression_levels <- c(
  "GEN_basic_cp",
  "GEN_basic_cp_DEAmet",
  "GEN_met_cp",
  "GEN_met_cp_CRGS",
  "GEN_EPI_basic_cp",
  "GEN_EPI_core_cp",
  "GEN_EPI_global_cp"
)

ggplot(
  dt_prog,
  aes(
    factor(FeatureModel, levels = progression_levels),
    ROC_AUC,
    group = Cancer,
    colour = Cancer
  )
) +
  geom_line(alpha = 0.4) +
  geom_point() +
  stat_summary(
    aes(group = 1),
    fun = median,
    geom = "line",
    linewidth = 1.5,
    colour = "black"
  )












metrics_dt2 <- rbindlist(list(
  summary_dt_noweights[, .(DSM, Learner, Weight, Approach, value = PR_AUC_mean, Metric = "PR-AUC")],
  summary_dt_noweights[, .(DSM, Learner, Weight, Approach, value = ROC_AUC_mean, Metric = "ROC-AUC")]))


ggplot() +
  
  # --- FEATDESIGN (boxplot + jitter)
  geom_boxplot(
    data = metrics_dt2[Approach == "FEATEX"],
    aes(x = DSM, y = value, fill = Learner),
    alpha = 0.8
  ) +
  
  geom_jitter(
    data = metrics_dt2[Approach == "FEATEX"],
    aes(x = DSM, y = value, color = Weight),
    width = 0.15,
    size = 1.5,
    alpha = 0.5
  ) +
  
  # --- CORR (points only)
  geom_point(
    data = metrics_dt2[Approach == "CORR"],
    aes(x = DSM, y = value, color = Learner),
    size = 3,
    position = position_dodge(width = 0.4)
  ) +
  
  # 2 dimensions now
  facet_grid(DSM ~ Metric, scales = "free_y") +
  
  scale_fill_manual(values = learner_table_colors) +
  
  # separate color scale logic
  scale_color_manual(values = c(
    learner_table_colors,
    notW = "#999999", W2 = "#E69F00",
    W5 = "#56B4E9", W10 = "#D55E00"
  )) +
  
  theme_classic(base_size = 13) +
  theme(
    strip.text = element_text(face = "bold", size = 12),
    legend.position = "right"
  ) +
  
  labs(
    title = "Model performance across DSM, metric and approach",
    y = "Score",
    fill = "Learner",
    color = "Learner / Weight"
  )



# 
# plot_dt <- summary_dt[, .(DSM, learner, weight, PR_AUC_mean, approach)]
# 
# ggplot(plot_dt, aes(x = DSM, y = PR_AUC_mean, fill = learner)) +
#   geom_boxplot(position = position_dodge(width = 0.75)) +
#   # highlight RF weights explicitly
#   geom_point(data = plot_dt[learner == "RF"], aes(color = weight),
#              position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.75),
#              size = 1.5, alpha = 0.4) +
#   facet_wrap(~ approach) +
#   scale_fill_manual(values = learner_colors) +
#   scale_color_brewer(palette = "Dark2") +
#   theme_classic(base_size = 13) +
#   theme(strip.text = element_text(face = "bold"),
#         legend.position = "right") +
#   labs(title = "Model performance across DSM, learner and weighting",
#        y = "PR-AUC", fill = "Learner", color = "Weight")
# 
# 
# ggplot() +
#   
#   # --- FEATDESIGN (boxplot + points)
#   geom_boxplot(
#     data = summary_dt[approach == "featdesign"],
#     aes(x = DSM, y = PR_AUC_mean, fill = learner),
#     alpha = 0.8
#   ) +
#   
#   geom_jitter(
#     data = summary_dt[approach == "featdesign"],
#     aes(x = DSM, y = PR_AUC_mean, color = weight),
#     width = 0.15,
#     size = 1.5,
#     alpha = 0.5
#   ) +
#   
#   # --- CORR (points only!)
#   geom_point(
#     data = summary_dt[approach == "corr"],
#     aes(x = DSM, y = PR_AUC_mean, color = learner),
#     size = 3,
#     position = position_dodge(width = 0.4)
#   ) +
#   
#   facet_wrap(~ approach, scales = "free_y") +
#   
#   scale_fill_manual(values = learner_colors) +
#   scale_color_manual(values = learner_colors) +
#   
#   theme_classic(base_size = 13) +
#   theme(
#     strip.text = element_text(face = "bold"),
#     legend.position = "right"
#   ) +
#   
#   labs(
#     title = "Model performance across DSM and approach",
#     y = "PR-AUC",
#     fill = "Learner",
#     color = "Learner / Weight"
#   )
# 
# 
# 
# 
# plot_dt <- summary_dt[, .(DSM, learner, weight, ROC_AUC_mean, approach)]
# 
# ggplot(plot_dt, aes(x = DSM, y = ROC_AUC_mean, fill = learner)) +
#   geom_boxplot(position = position_dodge(width = 0.75)) +
#   # highlight RF weights explicitly
#   geom_point(data = plot_dt[learner == "RF"], aes(color = weight),
#              position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.75),
#              size = 1.5, alpha = 0.4) +
#   facet_wrap(~ approach) +
#   scale_fill_manual(values = learner_colors) +
#   scale_color_brewer(palette = "Dark2") +
#   theme_classic(base_size = 13) +
#   theme(strip.text = element_text(face = "bold"),
#         legend.position = "right") +
#   labs(title = "Model performance across DSM, learner and weighting",
#        y = "PR-AUC", fill = "Learner", color = "Weight")
# 
# 
# ggplot() +
#   
#   # --- FEATDESIGN (boxplot + points)
#   geom_boxplot(
#     data = summary_dt[approach == "featdesign"],
#     aes(x = DSM, y = ROC_AUC_mean, fill = learner),
#     alpha = 0.8
#   ) +
#   
#   geom_jitter(
#     data = summary_dt[approach == "featdesign"],
#     aes(x = DSM, y = ROC_AUC_mean, color = weight),
#     width = 0.15,
#     size = 1.5,
#     alpha = 0.5
#   ) +
#   
#   # --- CORR (points only!)
#   geom_point(
#     data = summary_dt[approach == "corr"],
#     aes(x = DSM, y = ROC_AUC_mean, color = learner),
#     size = 3,
#     position = position_dodge(width = 0.4)
#   ) +
#   
#   facet_wrap(~ approach, scales = "free_y") +
#   
#   scale_fill_manual(values = learner_colors) +
#   scale_color_manual(values = learner_colors) +
#   
#   theme_classic(base_size = 13) +
#   theme(
#     strip.text = element_text(face = "bold"),
#     legend.position = "right"
#   ) +
#   
#   labs(
#     title = "Model performance across DSM and approach",
#     y = "ROC-AUC",
#     fill = "Learner",
#     color = "Learner / Weight"
#   )






















feature_rank <- summary_dt_noweights[, .(mean_PRAUC = mean(PR_AUC_mean, na.rm = TRUE)),
                                     by = FeatureModel][order(-mean_PRAUC)]

ggplot(feature_rank[1:25],
       aes(x = reorder(FeatureModel, mean_PRAUC), y = mean_PRAUC)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  theme_classic() +
  labs(title = "Top feature models", x = "", y = "Mean PR-AUC")





heat_dtpr <- summary_dt_noweights[, .(mean_PRAUC = mean(PR_AUC_mean)),
                                by = .(FeatureModel, Learner)]

ggplot(heat_dtpr, aes(x = Learner, y = FeatureModel, fill = mean_PRAUC)) +
  geom_tile() +
  scale_fill_viridis_c() +
  theme_classic() +
  labs(title = "Performance heatmap")


heat_dtroc <- summary_dt_noweights[, .(mean_ROCAUC = mean(ROC_AUC_mean)),
                                by = .(FeatureModel, Learner)]

ggplot(heat_dtroc, aes(x = Learner, y = FeatureModel, fill = mean_ROCAUC)) +
  geom_tile() +
  scale_fill_viridis_c() +
  theme_classic() +
  labs(title = "Performance heatmap")





top_models <- summary_dt[order(-PR_AUC_mean)][, head(.SD, 5),by = .(DSM)]

ggplot(top_models,
       aes(x = reorder(feature_model, PR_AUC_mean),
           y = PR_AUC_mean,
           fill = learner)) +
  geom_col(position = "dodge") +
  coord_flip() +
  facet_wrap(~ DSM, scales = "free_y") +
  theme_classic() +
  labs(title = "Top models per DSM")

ggplot(top_models,
       aes(x = reorder(feature_model, PR_AUC_mean),
           y = PR_AUC_mean,
           fill = learner)) +
  geom_col(position = "dodge") +
  coord_flip() +
  facet_grid(DSM ~ weight) +
  theme_classic() +
  labs(title = "Top models by DSM and weight")

plot_dt <- summary_dt[, .(mean_PRAUC = mean(PR_AUC_mean)),
                      by = .(feature_model, learner, weight, DSM)]

ggplot(plot_dt,
       aes(x = learner,
           y = mean_PRAUC,
           fill = weight)) +
  geom_col(position = "dodge") +
  facet_wrap(~ DSM) +
  theme_classic() +
  labs(title = "Performance per learner and weight")

heat_dt <- summary_dt[, .(mean_PRAUC = mean(PR_AUC_mean)),
                      by = .(feature_model, learner)]

ggplot(heat_dt,
       aes(x = learner, y = feature_model, fill = mean_PRAUC)) +
  geom_tile() +
  scale_fill_viridis_c() +
  theme_classic() +
  labs(title = "Feature model × learner performance")


best_models <- summary_dt[, .SD[which.max(PR_AUC_mean)],
                          by = .(DSM, feature_model, learner, weight)]

ggplot(best_models,
       aes(x = learner, y = PR_AUC_mean, fill = weight)) +
  geom_col(position = "dodge") +
  facet_wrap(~ DSM) +
  theme_classic()


summary_dt[, model_class := fifelse(
  grepl("^CORR", ModelW), "CORR",
  fifelse(grepl("^M0_", ModelW), "M0_baseline",
          fifelse(grepl("^M1_", ModelW), "M1_single",
                  fifelse(grepl("^M2_", ModelW), "M2_pair",
                          fifelse(grepl("^M3_", ModelW), "M3_triplet",
                                  fifelse(grepl("^M4_", ModelW), "M4_quartet",
                                          fifelse(grepl("^M5_", ModelW), "M5_all",
                                                  fifelse(grepl("^M6_", ModelW), "M6_MUTEX",
                                                          fifelse(grepl("^M7_", ModelW), "M7_allM", "other")))))))))]

metrics_dt <- rbindlist(
  list(summary_dt[, 
                  .(Cancer, DSM, ModelW, model_class, Mean = ROC_AUC_mean, SD = ROC_AUC_sd, Metric = "ROC_AUC")],
       summary_dt[, .(Cancer, DSM, ModelW, model_class, Mean = PR_AUC_mean, SD   = PR_AUC_sd, Metric = "PR_AUC")]))


ggplot(metrics_dt, aes(x = model_class, y = Mean, fill = model_class)) +
  geom_col() +
  geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD), width = 0.2) +
  facet_grid(Metric ~ DSM) +
  theme_bw() +
  labs(
    title = "Model performance (mean ± SD)",
    y = "Score",
    x = "Model"
  ) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6))


plot_dt <- metrics_dt[, .(Mean = mean(Mean, na.rm = TRUE)),
                      by = .(Cancer, ModelW, DSM, Metric)]

plot_dt[, DSM := factor(DSM, levels = c("DSM1", "DSM2", "DSM3"))]

ggplot(plot_dt,
       aes(x = ModelW, y = Cancer, fill = Mean)) +
  geom_tile(color = "white", linewidth = 0.25) +
  facet_grid(DSM ~ Metric) +
  scale_fill_gradient2(
    low = "#3B0F70",
    mid = "grey95",
    high = "#0F9D8C",
    midpoint = 0.6,
    limits = c(0.4, 1),
    oob = scales::squish,
    na.value = "grey85",
    name = "Performance"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(size = 6, angle = 90, vjust = 0.5),
    axis.text.y = element_text(size = 10),
    strip.text = element_text(size = 12, face = "bold"),
    panel.grid = element_blank()
  ) +
  labs(
    title = "Model performance across DSM and metrics",
    subtitle = "Mean ROC-AUC and PR-AUC"
  )




top_models <- summary_dt[
  order(-PR_AUC_mean)
][1:30, unique(ModelW)]

metrics_top <- metrics_dt[ModelW %in% top_models]








ggplot(summary_dt,
       aes(x = approach, y = PR_AUC_mean, fill = approach)) +
  geom_boxplot() +
  facet_wrap(~ DSM) +
  theme_classic()



ggplot(summary_dt,
       aes(x = model_class, y = PR_AUC_mean, fill = model_class)) +
  geom_boxplot() +
  facet_wrap(~ DSM) +
  theme_classic() +
  labs(title = "Performance by model class")


ggplot(summary_dt[approach == "featdesign"],
       aes(x = weight, y = PR_AUC_mean, fill = weight)) +
  geom_boxplot() +
  facet_wrap(~ DSM) +
  theme_classic() +
  labs(title = "Effect of class weights")


# best_class <- summary_dt[best_class  , .SD[which.max(PR_AUC_mean)],
#                          by = .(DSM, model_class)
# ]
# 
# ggplot(best_class,
#        aes(x = model_class,
#            y = PR_AUC_mean,
#            fill = model_class)) +
#   geom_col() +
#   facet_wrap(~ DSM) +
#   theme_classic() +
#   labs(
#     title = "Best model per class and DSM",
#     x = "Model class",
#     y = "PR-AUC"
#   )


read_confusion <- function(run_path) {
  
  f <- list.files(file.path(run_path, "evaluation/confusion"),
                  pattern = "confusions", full.names = TRUE)
  
  if (!length(f)) return(NULL)
  
  dt <- readRDS(f[1])
  
  dt[, run := basename(run_path)]
  
  return(dt)
}


conf_dt <- rbindlist(
  lapply(runs_latest, read_confusion),
  fill = TRUE
)

conf_dt <- merge(
  conf_dt,
  metadata_latest[, .(run, feature_model, learner, weight, approach)],
  by = "run",
  all.x = TRUE
)

conf_dt[, ModelW := ifelse(
  weight == "notW",
  paste(feature_model, learner, sep = "_"),
  paste(feature_model, learner, weight, sep = "_")
)]

conf_dt[, model_class := fifelse(
  grepl("^CORR", ModelW), "CORR",
  fifelse(grepl("^M0_", ModelW), "M0_baseline",
          fifelse(grepl("^M1_", ModelW), "M1_single",
                  fifelse(grepl("^M4_", ModelW), "M4_quartet",
                          fifelse(grepl("^M6_", ModelW), "M6_MUTEX", "other")))))
  ]


ggplot(
  conf_dt[
    ModelW == "CORR_RF" &
      DSM == "DSM1" &
      Type == "default"
  ],
  aes(x = Predicted, y = Actual, fill = Count)
) +
  geom_tile(color = "white") +
  geom_text(aes(label = Count)) +
  coord_equal() +
  theme_minimal() +
  labs(title = "Confusion matrix: CORR_RF (DSM1)")





























metadata_dt <- rbindlist(lapply(runs, read_metadata), fill = TRUE)


metadata_dt[is.na(approach),
            approach := fifelse(!is.na(feature_model) & grepl("^M", feature_model), "featdesign", "corr")]

metadata_dt[, run := basename(run_id)]
metadata_latest <- metadata_dt[order(-timestamp), .SD[1], 
                               by = .(cancer_type, DSM, feature_model, learner, weight, approach)]







summary_dt <- rbindlist(lapply(runs, read_summary_only), fill = TRUE)

stopifnot(all(c("feature_model", "learner", "weight", "DSM") %in% names(summary_dt)))
summary_dt[, approach := ifelse(feature_model == "CORR", "corr", "featdesign")]

best_overall <- summary_dt[which.max(PR_AUC_mean)]
best_per_dsm <- summary_dt[, .SD[which.max(PR_AUC_mean)], by = DSM]
best_per_learner <- summary_dt[, .SD[which.max(PR_AUC_mean)], by = learner]
best_per_model <- summary_dt[, .SD[which.max(PR_AUC_mean)], by = feature_model]
best_per_approach <- summary_dt[, .SD[which.max(PR_AUC_mean)], by = approach]

### ... Comparisons
summary_dt[, .(mean_PRAUC = mean(PR_AUC_mean, na.rm = TRUE)), by = approach]
summary_dt[, .(mean_PRAUC = mean(PR_AUC_mean, na.rm = TRUE)), by = learner]
summary_dt[, .(mean_PRAUC = mean(PR_AUC_mean, na.rm = TRUE)), by = weight]
summary_dt[, .(mean_PRAUC = mean(PR_AUC_mean, na.rm = TRUE)), by = feature_model][order(-mean_PRAUC)]

top_models <- summary_dt[order(-PR_AUC_mean)][1:10]
runs_selected <- runs[basename(runs) %in% top_models$run]





# 
# 
# 
# 
# read_run <- function(run_path) {
#   
#   safe_read <- function(path) {
#     if (file.exists(path)) readRDS(path) else NULL
#     }
#   
#   metrics_file <- list.files(file.path(run_path, "evaluation/metrics"), pattern = "summary_table", full.names = TRUE)
#   threshold_file <- list.files(file.path(run_path, "evaluation/thresholds"), pattern = "threshold_summary", full.names = TRUE)
#   confusion_file <- list.files(file.path(run_path, "evaluation/confusion"), pattern = "confusions", full.names = TRUE)
#   importance_file <- list.files(file.path(run_path, "importance"), pattern = "summary", full.names = TRUE)
#   
#   list(run = basename(run_path),
#        summary = if (length(metrics_file)) readRDS(metrics_file[1]) else NULL,
#        thresholds = if (length(threshold_file)) readRDS(threshold_file[1]) else NULL,
#        confusion = if (length(confusion_file)) readRDS(confusion_file[1]) else NULL,
#        importance = if (length(importance_file)) readRDS(importance_file[1]) else NULL)
#   }
# 
# read_summary_only <- function(run_path) {
#   
#   f <- list.files(file.path(run_path, "evaluation/metrics"), pattern = "summary_table", full.names = TRUE)
#   
#   if (length(f)) {
#     dt <- readRDS(f[1])
#     dt[, run := basename(run_path)]
#     return(dt)
#     } else {
#       return(NULL)
#       }
#   }
# 
# summary_dt <- rbindlist(lapply(runs, read_summary_only), fill = TRUE)
# 
# 
# summary_dt[, weight := ifelse(grepl("_W[0-9]+$", ModelW),
#                               sub(".*_(W[0-9]+)$", "\\1", ModelW),
#                               "notW")]
# 
# summary_dt[, learner_clean := ifelse(
#   weight != "notW",
#   sub(".*_([^_]+)_[^_]+$", "\\1", ModelW),
#   sub(".*_([^_]+)$", "\\1", ModelW)
# )]
# 
# summary_dt[, feature_model := ifelse(
#   grepl("_", ModelW),
#   ifelse(weight != "notW",
#          sub("_(?:[^_]+)_[^_]+$", "", ModelW),
#          sub("_[^_]+$", "", ModelW)),
#   "CORR"
# )]
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# # data_list <- lapply(runs, read_run)
# 
# summary_dt <- rbindlist(lapply(data_list, function(x) x$summary), fill = TRUE)
# summary_dt[is.na(feature_model), feature_model := "CORR"]
# 
# head(summary_dt)
# 
# 
# threshold_dt <- rbindlist(
#   lapply(data_list, function(x) {
#     if (!is.null(x$thresholds)) {
#       cbind(run = x$run, x$thresholds)
#     }
#   }), fill = TRUE)
# 




















# if (!"approach" %in% names(metadata_dt)) {
#   metadata_dt[, approach := NA_character_]
#   }

# metadata_dt[is.na(feature_model), feature_model := "CORR"]
# 
# metadata_dt[is.na(approach), 
#             approach := fifelse(grepl("^M", feature_model), "featdesign", "corr")]

# metadata_dt[, run := run_id]
# summary_dt[, approach := ifelse(feature_model == "CORR", "corr", "featdesign")]





# # feats_DE <- c("deaGain", "deaLoss", "deaLossMet", "deaMet", "deaMut", "deaMutLoss", "deaMutMet", "deaMutMetLoss")
# 
# ### ... 2.1. Select features ----
# ### ... A. Epigenomic
# DE_met <- grep("Met", feats_DE, value = TRUE)
# MUTEX_met <- grep("met", mutexcombinations$Comparison, value = TRUE)
# PATH_crg <- "pathscrgs"
# PATH_cpcrg <- "pathsCPcrgs"
# ATAC <- c("ATACseqGI", "ATACseqPANCAN")
# 
# ### ... B. Genomic
# DE_nomet <- setdiff(feats_DE, DE_met)
# MUTEX_nomet <- mutexcombinations[!grepl("met", Comparison), Comparison]
# PATH_cp <- "pathsCP"
# PATH_dSL <- "dSL_pathsdSL"
# 
# ### ... C. Others
# COEXPR <- "correlexpr"
# MUTEX_metexpr <- mutexcombinations[grepl("met", Comparison) & grepl("over|under", Comparison), Comparison]
# MUTEX_no_metexpr <- mutexcombinations[!grepl("met", Comparison) & grepl("over|under", Comparison), Comparison]
# 
# 
# ### ... 2.2. Define models: 24 ----
# feature_models <- list(
#   ## BASELINES: 4
#   GEN_basic_cp = combine(DE_nomet, MUTEX_nomet, PATH_cp),
#   GEN_basic_dsl = combine(DE_nomet, MUTEX_nomet, PATH_dSL),
#   EPI_basic = combine(DE_met, MUTEX_met, PATH_crg, ATAC),
#   EPI_basic_cp = combine(DE_met, MUTEX_met, PATH_cpcrg, ATAC),
#   
#   ## BASELINE + COEXPR: 4
#   GEN_coexpr_cp = combine(DE_nomet, MUTEX_nomet, PATH_cp, COEXPR),
#   GEN_coexpr_dsl = combine(DE_nomet, MUTEX_nomet, PATH_dSL, COEXPR),
#   EPI_coexpr = combine(DE_met, MUTEX_met, PATH_crg, ATAC, COEXPR),
#   EPI_coexpr_cp = combine(DE_met, MUTEX_met, PATH_cpcrg, ATAC, COEXPR),
#   
#   ## EXPRESSION: 4
#   GEN_expr_cp = combine(DE_nomet, MUTEX_no_metexpr, PATH_cp),
#   GEN_expr_dsl = combine(DE_nomet, MUTEX_no_metexpr, PATH_dSL),
#   EPI_expr = combine(DE_met, MUTEX_metexpr, PATH_crg, ATAC),
#   EPI_expr_cp = combine(DE_met, MUTEX_metexpr, PATH_cpcrg, ATAC),
#   
#   ## REG INTER + COEXPR: 4
#   GEN_expr_cp_coexpr = combine(DE_nomet, MUTEX_no_metexpr, PATH_cp, COEXPR),
#   GEN_expr_dsl_coexpr = combine(DE_nomet, MUTEX_no_metexpr, PATH_dSL, COEXPR),
#   EPI_expr_coexpr = combine(DE_met, MUTEX_metexpr, PATH_crg, ATAC, COEXPR),
#   EPI_expr_cp_coexpr = combine(DE_met, MUTEX_metexpr, PATH_cpcrg, ATAC, COEXPR),
#   
#   ## FULL EPI: 1
#   EPI_full = combine(DE_met, MUTEX_met, MUTEX_metexpr, PATH_crg, ATAC, COEXPR),
#   
#   ## METHYLATION: 4
#   GEN_nomet = combine(DE_nomet, MUTEX_nomet),
#   GEN_no_metexpr = combine(DE_nomet, MUTEX_no_metexpr),
#   EPI_met = combine(DE_met, MUTEX_met),
#   EPI_metexpr = combine(DE_met, MUTEX_metexpr),
#   
#   ## EPIGENOMIC FAMILIES: 3
#   GEN_mutex_no_metexpr = MUTEX_no_metexpr,
#   EPI_mutex_metexpr = MUTEX_metexpr,
#   EPI_crgs = PATH_crg
# )



summary_dt_featex_dsm3 <- summary_dt_noweights %>% filter(DSM == "DSM3") %>% filter(Approach == "FEATEX")
summary_dt_featex_dsm1 <- summary_dt_noweights %>% filter(DSM == "DSM1") %>% filter(Approach == "FEATEX")

summary_dt_noweights_dsm3 <- summary_dt_noweights %>% filter(DSM == "DSM3") %>% filter(Approach != "FEATEX")
summary_dt_noweights_dsm1 <- summary_dt_noweights %>% filter(DSM == "DSM1") %>% filter(Approach != "FEATEX")


ggarrange(
  ggplot(summary_dt_featex_dsm1, aes(x = Learner, y = FeatureModel, fill = ROC_AUC_mean)) +
    facet_grid(. ~ DSM) +
    geom_tile(color = "white", linewidth = 0.25) +
    scale_fill_gradient2(low = "#3B0F70", mid = "grey95", high = "#0F9D8C",
                         midpoint = mean(summary_dt_featex_dsm1$ROC_AUC_mean, na.rm = TRUE),
                         name = "ROC-AUC") +
    theme(strip.text = element_text(face = "bold", size = 14),
          plot.title = element_text(face = "bold")) +
    labs(title = "ROC-AUC"),
  
  ggplot(summary_dt_featex_dsm3,
         aes(x = Learner, y = FeatureModel, fill = ROC_AUC_mean)) +
    facet_grid(. ~ DSM) +
    geom_tile(color = "white", linewidth = 0.25) +
    scale_fill_gradient2(low = "#3B0F70", mid = "grey95", high = "#0F9D8C",
                         midpoint = mean(summary_dt_featex_dsm3$ROC_AUC_mean, na.rm = TRUE),
                         name = "ROC-AUC") +
    theme(strip.text = element_text(face = "bold", size = 14),
          plot.title = element_text(face = "bold")) +
    labs(title = ""))



ggarrange(
  
  ggplot(summary_dt_noweights_dsm1, aes(x = Learner, y = FeatureModel, fill = ROC_AUC_mean)) +
    facet_grid(. ~ DSM) +
    geom_tile(color = "white", linewidth = 0.25) +
    scale_fill_gradient2(low = "#3B0F70", mid = "grey95", high = "#0F9D8C",
                         midpoint = mean(summary_dt_noweights_dsm1$ROC_AUC_mean, na.rm = TRUE),
                         name = "ROC-AUC") +
    theme(strip.text = element_text(face = "bold", size = 14),
          plot.title = element_text(face = "bold")) +
    labs(title = "ROC-AUC"),
  
  ggplot(summary_dt_noweights_dsm3, aes(x = Learner, y = FeatureModel, fill = ROC_AUC_mean)) +
    facet_grid(. ~ DSM) +
    geom_tile(color = "white", linewidth = 0.25) +
    scale_fill_gradient2(low = "#3B0F70", mid = "grey95", high = "#0F9D8C",
                         midpoint = mean(summary_dt_noweights_dsm3$ROC_AUC_mean, na.rm = TRUE),
                         name = "ROC-AUC") +
    theme(strip.text = element_text(face = "bold", size = 14),
          plot.title = element_text(face = "bold")) +
    labs(title = "")
)


ggarrange(
  ggplot(summary_dt_noweights_dsm1, aes(x = Learner, y = FeatureModel, fill = Accuracy)) +
    facet_grid(. ~ DSM) +
    geom_tile(color = "white", linewidth = 0.25) +
    scale_fill_gradient2(low = "#3B0F70", mid = "grey95", high = "#0F9D8C",
                         midpoint = mean(summary_dt_noweights_dsm1$ROC_AUC_mean, na.rm = TRUE),
                         name = "ROC AUC") +
    theme(strip.text = element_text(face = "bold", size = 14), 
          plot.title = element_text(face = "bold")) +
    labs(title = "Accuracy"),
  
  ggplot(summary_dt_noweights_dsm3, aes(x = Learner, y = FeatureModel, fill = Accuracy)) +
    facet_grid(. ~ DSM) +
    geom_tile(color = "white", linewidth = 0.25) +
    scale_fill_gradient2(low = "#3B0F70", mid = "grey95", high = "#0F9D8C",
                         midpoint = mean(summary_dt_noweights_dsm3$ROC_AUC_mean, na.rm = TRUE),
                         name = "ROC") +
    theme(strip.text = element_text(face = "bold", size = 14),
          plot.title = element_text(face = "bold")) +
    labs(title = "")
)


### fin ----

# ggplot(cancer_perf, aes(reorder(Cancer, BestPR), BestPR)) +
#   geom_col(fill = "#5064C2") +
#   coord_flip() +
#   theme_sl() +
#   xlab("Cancer")
# 
# p_cancerpr <- ggplot(cancer_perf, aes(reorder(Cancer, BestPR), BestPR)) +
#   geom_col(fill = "#C94C6D") +
#   coord_flip() +
#   theme_sl() +
#   xlab("Cancer Type")

# featex_catalog[, Subclass := fcase(grepl("^M0", FeatureModel), "Baseline",
#                                    grepl("^M1", FeatureModel), "Single family",
#                                    grepl("^M4", FeatureModel), "Family exclusion",
#                                    grepl("^M5", FeatureModel), "FULL",
#                                    grepl("^M6", FeatureModel), "MUTEX subfamilies",
#                                    grepl("^M7", FeatureModel), "Integrated families + MUTEX subfamilies")]
# 
# featex_catalog[, MainClass:= fcase(grepl("^M0", FeatureModel), "Baseline",
#                                    grepl("^M1", FeatureModel), "Single family",
#                                    grepl("^M4", FeatureModel), "Family exclusion",
#                                    grepl("^M5", FeatureModel), "FULL",
#                                    grepl("^M6", FeatureModel), "MUTEX subfamilies",
#                                    grepl("^M7", FeatureModel), "Integrated families")]

# featex_catalog[, MutexSubtype := fcase(grepl("sUU",  FeatureModel), "UU",
#                                        grepl("sOO",  FeatureModel), "OO",
#                                        grepl("sUO",  FeatureModel), "UO",
#                                        grepl("sOU",  FeatureModel), "OU",
#                                        grepl("1vs1", FeatureModel), "1vs1",
#                                        grepl("4vs1", FeatureModel), "4vs1",
#                                        grepl("4vs4", FeatureModel), "4vs4",
#                                        FeatureModel == "M1_M",      "MUTEX",
#                                        default = NA_character_)]




# featex_catalog[, Order := fcase(Label == "Baseline", 1L,
#                                 Label == "Baseline + ATAC", 2L,
#                                 
#                                 Label == "DEA", 3L,
#                                 Label == "PATH", 4L,
#                                 Label == "ATAC", 5L,
#                                 Label == "COEXPR", 6L,
#                                 
#                                 Label == "UU", 7L,
#                                 Label == "OO", 8L,
#                                 Label == "UO", 9L,
#                                 Label == "OU", 10L,
#                                 
#                                 Label == "1vs1", 11L,
#                                 Label == "4vs1", 12L,
#                                 Label == "4vs4", 13L,
# 
#                                 Label == "MUTEX exclusion", 14L,
#                                 
#                                 Label == "ALL + UU", 15L,
#                                 Label == "ALL + OO", 16L,
#                                 Label == "ALL + UO", 17L,
#                                 Label == "ALL + OU", 18L,
#                                 
#                                 Label == "ALL + 1vs1", 19L,
#                                 Label == "ALL + 4vs1", 20L,
#                                 Label == "ALL + 4vs4", 21L)]
# 
# featex_catalog[, OrderFam := fcase(Label == "DEA", 1L,
#                                    Label == "PATH", 2L,
#                                    Label == "ATAC", 3L,
#                                    Label == "COEXPR", 4L,
#                                    
#                                    Label == "MUTEX exclusion", 5L,
#                                    
#                                    Label == "Baseline", 6L,
#                                    Label == "Baseline + ATAC", 7L,
#                                    
#                                    Label == "UU", 8L,
#                                    Label == "OO", 9L,
#                                    Label == "UO", 10L,
#                                    Label == "OU", 11L,
#                                    
#                                    Label == "1vs1", 12L,
#                                    Label == "4vs1", 13L,
#                                    Label == "4vs4", 14L,
# 
#                                    Label == "ALL + UU", 15L,
#                                    Label == "ALL + OO", 16L,
#                                    Label == "ALL + UO", 17L,
#                                    Label == "ALL + OU", 18L,
#                                    
#                                    Label == "ALL + 1vs1", 19L,
#                                    Label == "ALL + 4vs1", 20L,
#                                    Label == "ALL + 4vs4", 21L)]


# featex_catalog[, Backbone := fcase(FeatureModel == "M1_P", "PATH",
#                                    grepl("^M6", FeatureModel), "MUTEX",
#                                    grepl("^M7", FeatureModel), "ALL + MUTEX",
#                                    default = "GENERAL")]
# 
# featex_catalog[, Progression := fcase(grepl("^M0", FeatureModel), "Baseline",
#                                       grepl("^M1", FeatureModel), "Single family",
#                                       grepl("^M4", FeatureModel), "Family exclusion",
#                                       grepl("^M5", FeatureModel), "Full",
#                                       grepl("^M6", FeatureModel), "MUTEX only",
#                                       grepl("^M7", FeatureModel), "Integrated + MUTEX")]

# featex_catalog[, Family := fcase(FeatureModel == "M0_base",       "Baseline",
#                                  FeatureModel == "M0_dSL",        "dSL baseline",
#                                  FeatureModel == "M0_base_A",     "Baseline + ATAC",
#                                  FeatureModel == "M0_dSL_A",      "dSL baseline + ATAC",
#                                  FeatureModel == "M1_DE",         "DEA",
#                                  FeatureModel == "M1_P",          "PATH",
#                                  FeatureModel == "M1_A",          "ATAC",
#                                  FeatureModel == "M1_C",          "COEXPR",
#                                  FeatureModel == "M1_M",          "MUTEX",
#                                  FeatureModel == "M4_noM",        "Family exclusion",
#                                  FeatureModel == "M5_ALL",        "FULL",
#                                  FeatureModel == "M6_MUTEX_sUU",  "UU",
#                                  FeatureModel == "M6_MUTEX_sOO",  "OO",
#                                  FeatureModel == "M6_MUTEX_sUO",  "UO",
#                                  FeatureModel == "M6_MUTEX_sOU",  "OU",
#                                  FeatureModel == "M6_MUTEX_1vs1", "1vs1",
#                                  FeatureModel == "M6_MUTEX_4vs4", "4vs4",
#                                  FeatureModel == "M6_MUTEX_4vs1", "4vs1",
#                                  FeatureModel == "M7_ALL_M_sUU",  "UU",
#                                  FeatureModel == "M7_ALL_M_sOO",  "OO",
#                                  FeatureModel == "M7_ALL_M_sUO",  "UO",
#                                  FeatureModel == "M7_ALL_M_sOU",  "OU",
#                                  FeatureModel == "M7_ALL_M_1vs1", "1vs1",
#                                  FeatureModel == "M7_ALL_M_4vs4", "4vs4",
#                                  FeatureModel == "M7_ALL_M_4vs1", "4vs1",
#                                  default = FeatureModel)]


# 
# # 
# # epigen_catalog[, Variant := fcase(grepl("expr", FeatureModel) & !grepl("coexpr", FeatureModel), "Expression",
# #                                   grepl("expr.*coexpr|coexpr.*expr", FeatureModel), "Expression + Coexpression",
# #                                   grepl("expr.*large|expr.*small", FeatureModel), "Expression + PATHS",
# #                                   grepl("coexpr.*large|coexpr.*small", FeatureModel), "Expression + PATHS",
# #                                   
# #                                   grepl("coexpr", FeatureModel), "Coexpression",
# #                                   
# #                                   grepl("EPI_metexpr", FeatureModel), "Methyl + Expression",
# #                                   grepl("EPI_met", FeatureModel), "Methyl",
# #                                   grepl("mutex_metexpr", FeatureModel), "Methyl-Expression",
# #                                   grepl("_mutex_no_metexpr", FeatureModel), "Expr",
# #                                   grepl("EPI_full", FeatureModel), "Expression + Coexpression",
# #                                   grepl("GEN_nomet", FeatureModel), "Methyl",
# #                                   
# #                                   
# #                                   grepl("large|small", FeatureModel), "PATHS",
# #                                   grepl("basic", FeatureModel), "Baseline",
# #                                   
# #                                   grepl("crgs", FeatureModel), "CRGs")]
# 
# epigen_catalog[, Pathway := fcase(grepl("_cp$", FeatureModel), "CP",
#                                   grepl("_kr$", FeatureModel), "KR",
#                                   grepl("_small", FeatureModel), "Small",
#                                   grepl("_large", FeatureModel), "Large",
#                                   default = NA_character_)]
# 
# epigen_catalog[, PathwayType := fcase(grepl("^GEN_", FeatureModel), "PATH",
#                                       grepl("^HYB_", FeatureModel), "PATH-CRG",
#                                       default = NA_character_)]
# 
# 
# 
# epigen_catalog[, Backbone := fcase(grepl("_cp$", FeatureModel), "CP",
#                                    grepl("_kr$", FeatureModel), "KR",
#                                    grepl("_small$", FeatureModel), "Small PATHS",
#                                    grepl("_large$", FeatureModel), "Large PATHS",
#                                    default = "GENERAL")]
# 
# epigen_catalog[, Family := fcase(
#   FeatureModel %in% c("GEN_nomet", "GEN_no_metexpr", "GEN_mutex_no_metexpr"), "MUTEX",
#   FeatureModel %in% c("EPI_met", "EPI_metexpr", "EPI_mutex_metexpr"), "Methylation",
#   FeatureModel == "EPI_crgs", "CRGs",
#   grepl("coexpr", FeatureModel), "Coexpression",
#   grepl("expr", FeatureModel), "Expression",
#   grepl("_small", FeatureModel), "Small PATHS",
#   grepl("_large", FeatureModel), "Large PATHS",
#   grepl("_cp$", FeatureModel), "CP",
#   grepl("_kr$", FeatureModel), "KR",
#   default = "Integrated")]
# 
# epigen_catalog[, Progression := fcase(
#   ModelClass == "GEN Baseline", "Baseline",
#   ModelClass == "EPI Baseline", "Methylation",
#   ModelClass == "GEN Transcriptomics", "Expression",
#   ModelClass == "EPI Transcriptomics", "Expression + Methylation",
#   ModelClass == "PATHS models", "Pathways",
#   ModelClass == "GEN Pathways", "Genomic + Pathways",
#   ModelClass == "GEN Transcriptomics + Pathways", "Expression + Pathways",
#   default = "Other")]

# epivalue_catalog[, Progression := fcase(
#   FeatureModel %in% c("GEN_basic_cp", "GEN_basic_kr"), "Baseline",
#   FeatureModel %in% c("GEN_met_cp", "GEN_met_kr"), "+ Methyl",
#   FeatureModel %in% c("GEN_EPI_basic_cp", "GEN_EPI_basic_kr"), "+ Methyl + CRGs + ATAC",
#   FeatureModel %in% c("GEN_EPI_core_cp", "GEN_EPI_core_kr"), "+ Methyl-Expr + CRGs + ATAC",
#   FeatureModel %in% c("GEN_EPI_global_cp", "GEN_EPI_global_kr"), "+ Methyl-Expr + CRGs + ATAC + Coexpression",
#   default = NA_character_)]
# 
# epivalue_catalog[, Pathway := fcase(grepl("_cp$", FeatureModel), "CP",
#                                     grepl("_kr$", FeatureModel), "KR",
#                                     default = NA_character_)]
# 
# 
# # epivalue_catalog[, Family := fcase(grepl("ATAC", FeatureModel), "ATAC",
# #                                    grepl("CRGS", FeatureModel), "CRGs",
# #                                    grepl("DEAmet", FeatureModel), "DEA-Methyl",
# #                                    grepl("MUTEXmet", FeatureModel), "MUTEX-Methyl",
# #                                    
# #                                    grepl("_cp$", FeatureModel), "CP",
# #                                    grepl("_kr$", FeatureModel), "KR",
# #                                    default = NA_character_)]
# 
# epivalue_catalog[, Family := fcase(grepl("ATAC", FeatureModel), "ATAC",
#                                    grepl("CRGS", FeatureModel), "CRGs",
#                                    grepl("DEAmet", FeatureModel), "DEA-Methyl",
#                                    grepl("MUTEXmet", FeatureModel), "MUTEX-Methyl",
#                                    grepl("_cp$", FeatureModel), "CP",
#                                    grepl("_kr$", FeatureModel), "KR",
#                                    grepl("^GEN_met_", FeatureModel), "Methylation",
#                                    grepl("^GEN_metexpr_", FeatureModel), "Methyl-Expr",
#                                    grepl("^GEN_EPI_basic_", FeatureModel), "Basic EPI",
#                                    grepl("^GEN_EPI_core_", FeatureModel), "EPI + Expr",
#                                    grepl("^GEN_EPI_global_", FeatureModel), "EPI + Expr + Coexpr",
#                                    default = "Integrated")]

# 
# overview_catalog[, Group2 := fcase(FeatureModel %in% c("FULL", "CORR"), "Global models",
#                                    grepl("^M0", FeatureModel), "Baseline",
#                                    FeatureModel %in% c("M1_DE", "M1_P", "M1_A", "M1_C", "M6_MUTEX_sUU", "M6_MUTEX_sOO",
#                                                        "M6_MUTEX_sUO", "M6_MUTEX_sOU", "M6_MUTEX_1vs1", "M6_MUTEX_4vs1",
#                                                        "M6_MUTEX_4vs4"), "Single families",
#                                    FeatureModel %in% c("M4_noM", "M5_ALL", "M7_ALL_M_sUU", "M7_ALL_M_sOO", 
#                                                        "M7_ALL_M_sUO", "M7_ALL_M_sOU", "M7_ALL_M_1vs1", "M7_ALL_M_4vs1",
#                                                        "M7_ALL_M_4vs4"), "Integrated families")]



# model_catalog <- rbindlist(list(global_catalog, featex_catalog, epigen_catalog, epivalue_catalog),
#                            fill = TRUE, use.names = TRUE)

# model_catalog_long <- rbindlist(list(global_catalog[, .(FeatureModel, Catalog)],
#                                      featex_catalog[, .(FeatureModel, Catalog)],
#                                      epigen_catalog[, .(FeatureModel, Catalog)],
#                                      epivalue_catalog[, .(FeatureModel, Catalog)]))

# catalog_membership <- model_catalog_long[, .(Catalogs = paste(sort(unique(Catalog)), collapse = ", ")), by = FeatureModel]
# model_catalog <- merge(model_catalog, catalog_membership, by = "FeatureModel", all.x = TRUE)


# model_catalog[, OmicsGroup := fifelse(
#   ## Explicit epigenomic models
#   grepl("^EPI_", FeatureModel), "EPI",
#   fifelse(
#     ## EPIVALUE models are all testing epigenomic additions
#     Catalog == "EPIVALUE", "EPI", 
#     fifelse(
#       ## FEATEX models containing ATAC or all features
#       FeatureModel %in% c("M0_base_A",
#         "M0_dSL_A",
#         "M1_A",
#         "M4_noM",
#         "M5_ALL",
#         grep("^M7_", FeatureModel, value = TRUE)
#       ),
#       
#       "EPI",
#       
#       "GEN"
#     )
#   )
# )]



# tbl_models <- catalog_report %>%
#   arrange(Approach, "Model class") %>%
#   gt() %>%
#   theme_gt_report(firstcol_align = "left", othercols_align = "left") %>%
#   cols_width(Model ~ px(180),
#              `Model class` ~ px(220),
#              Features ~ px(350),
#              Description ~ px(450)) %>%
#   add_report_spanner("Model catalog", header_color)

# tbl_models <- catalog_report %>%
#   arrange(ApproachLabel, "Model Description") %>%
#   select(-Approach) %>%
#   gt(groupname_col = "ApproachLabel") %>%
#   theme_gt_report(
#     firstcol_align = "left",
#     othercols_align = "left"
#   )

# tbl_models <- catalog_report %>%
#   arrange(ApproachLabel) %>%
#   select(-Approach) %>%
#   gt(groupname_col = "ApproachLabel") %>%
#   cols_width("Model ID" ~ px(180),
#              "Model Description" ~ px(150),
#              "Omics" ~ px(150),
#              "Feature Composition" ~ px(350),
#              "Group" ~ px(60)) %>%
#   # cols_width(everything() ~ pct(100)) %>%
#   theme_gt_report(firstcol_align = "left",
#                   othercols_align = "left") %>%
#   tab_options(table.width = pct(100))

## Averaged PR and ROC over learners
# perf_by_model <- results_dt_bp[,
#                                .(PR_AUC = mean(PR_AUC_mean), ROC_AUC = mean(ROC_AUC_mean)),
#                                by = .(Cancer, DSM, FeatureSpace, FeatureModel)]
# 
# 
# ggplot(perf_by_model, aes(FeatureSpace, PR_AUC, fill = FeatureSpace)) +
#   geom_boxplot(outlier.shape = NA, width = 0.5) +
#   geom_jitter(width = 0.15, alpha = 0.4, size = 1) +
#   facet_grid(DSM ~ Cancer) +
#   scale_fill_manual(values = omicsgroup_cols) +
#   labs(y = "PR AUC", x = "Feature space", fill = "Feature space") +
#   theme_bw(base_size = 12) +
#   theme(axis.title = element_text(face = "bold"),
#         axis.text = element_text(colour = "black"),
#         legend.position = "top",
#         legend.title = element_text(face = "bold"),
#         strip.background = element_rect(fill = "white", colour = "black"),
#         strip.text = element_text(face = "bold"))


# perf_by_cancer <- perf_by_model[,
#                                 .(PR_AUC = mean(PR_AUC), ROC_AUC = mean(ROC_AUC_mean)),
#                                 by = .(Cancer, DSM, FeatureSpace)]

## Is the distribution the same?
# stats <- results_dt_bp[, {
#   p <- kruskal.test(PR_AUC_mean ~ FeatureSpace)$p.value
#   .(pvalue = p)
#   },
#   by = .(Cancer, DSM) ]
# 
# pair_stats <- results_dt_bp[, {
#   pw <- pairwise.wilcox.test(PR_AUC_mean, FeatureSpace, p.adjust.method = "BH")
#   
#   data.table(Comparison = names(pw$p.value), p = as.vector(pw$p.value))
#   },
#   by = .(Cancer, DSM) ]
# 
# # stats[, p_label := paste0("Kruskal p=", signif(pvalue, 2))]


# ggplot(comparison_stats[Comparison == "GEN+EPI vs GEN"], aes(Cancer, DSM, fill = DeltaMedian)) +
#   geom_tile() +
#   geom_text(aes(label = sprintf("%.3f", DeltaMedian))) +
#   scale_fill_gradient2(low = "#377EB8",
#                        mid = "white",
#                        high = "#E41A1C",
#                        midpoint = 0) +
#   theme_bw()


# delta_labels <- comparison_stats[Comparison == "GEN+EPI vs GEN"]
# delta_labels[, label := sprintf("Δ=%.3f", DeltaMedian)]
# 
# ggplot(results_dt_bp, aes(FeatureSpace, PR_AUC_mean, fill = FeatureSpace)) +
#   geom_violin(alpha = 0.8, trim = FALSE) +
#   # geom_boxplot(width = 0.15, outlier.shape = NA) +
#   geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
#   geom_text(data = delta_labels, aes(x = 2, y = 1.05, label = label), inherit.aes = FALSE) +
#   facet_grid(DSM ~ Cancer) +
#   scale_fill_manual(values = c(GEN = "#377EB8",
#                                EPI = "#E41A1C",
#                                "GEN+EPI" = "#4DAF4A")) +
#   theme_bw()


# 
# stats <- perf_by_model[, {
#   p <- kruskal.test(PR_AUC ~ FeatureSpace)$p.value
#   .(pvalue = p)
#   },
#   by = .(Cancer, DSM) ]
# 
# pairwise.wilcox.test(x = dt$PR_AUC,
#                      g = dt$FeatureSpace,
#                      p.adjust.method = "BH")
# 
# 
# 
# kruskal.test(PR_AUC ~ FeatureSpace, data = perf_by_model)
# 
# pairwise.wilcox.test(perf_by_model$PR_AUC,
#                      perf_by_model$FeatureSpace,
#                      p.adjust.method = "BH")
# 


# wide <- dcast(perf_by_model,
#               Cancer + DSM ~ FeatureSpace,
#               value.var = "PR_AUC")
# 
# 
# wide[, Delta_GENEPI := `GEN+EPI` - pmax(GEN, EPI)]
# 
# ggplot(wide, aes(Cancer, Delta_GENEPI, fill = DSM)) +
#   geom_col(position = "dodge") +
#   geom_hline(yintercept = 0, linetype = 2) +
#   coord_flip() +
#   theme_bw()
# 
# 
# ggplot(wide, aes(DSM, Cancer, fill = Delta_GENEPI)) +
#   geom_tile() +
#   geom_text(aes(label = sprintf("%.3f", Delta_GENEPI))) +
#   scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
#                        midpoint = 0,
#                        name = "GEN+EPI\nGain") +
#   theme_bw()

# wide[, Delta_INT := `GEN+EPI` - GEN]

# cancer_order <- wide[, .(MeanDelta = mean(Delta_INT)), by = Cancer][order(MeanDelta), Cancer]
# wide[, Cancer := factor(Cancer, levels = cancer_order)]

# wide[, .(Median = median(Delta_INT),
#          IQR = IQR(Delta_INT),
#          Min = min(Delta_INT),
#          Max = max(Delta_INT))]

# median_gain <- median(wide$Delta_INT)

# ggplot(wide, aes(Cancer, Delta_INT, fill = DSM)) +
#   geom_col(position = position_dodge(width = 0.8)) +
#   geom_text(aes(label = sprintf("%.03f", Delta_INT)),
#             position = position_dodge(width = 0.8), hjust = -0.1, size = 3) +
#   geom_hline(yintercept = 0, linetype = 2) +
#   geom_vline(xintercept = median_gain, colour = "grey40", linetype = 3) +
#   coord_flip() +
#   scale_fill_manual(values = dsm_cols) +
#   theme_bw()

# wide[, TextCol := ifelse(Delta_INT > mean(range(wide$Delta_INT)), "white", "black")]


## , guides = "collect") & theme(legend.position = "top")

# p_deltaINT <- ggplot(wide, aes(DSM, Cancer, fill = BestType)) +
#   geom_tile(color = "white") +
#   # geom_text(aes(label = Label)) +
#   # geom_text(aes(label = sprintf("%.03f", Delta_INT), colour = TextCol)) +
#   # scale_fill_viridis_c(option = "magma", name ="Δ PR-AUC") +
#   geom_text(aes(label = sprintf("%.03f", Delta_INT), colour = TextCol)) +
#   scale_fill_manual(values = omicsgroup_cols) +
#   # scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
#   #                      midpoint = 0, limits = c(-lim, lim)) +
#   scale_colour_identity() +
#   labs(fill = "Δ PR-AUC (GEN+EPI - best unimodal)") +
#   theme_sl() +
#   guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))

# 
# ggplot(wide, aes(DSM, Cancer, fill = Delta_EPI)) +
#   geom_tile() +
#   geom_text(aes(label = sprintf("%.3f", Delta_EPI))) +
#   scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
#                        midpoint = 0,
#                        name = "GEN+EPI\nGain") +
#   theme_bw()



# 
# ggplot(results_dt_bp, aes(x = FeatureSpace, y = PR_AUC_mean, fill = FeatureSpace)) +
#   geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.8) +
#   geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
#   facet_grid(DSM ~ Cancer) +
#   scale_fill_manual(values = c(GEN = "#377EB8",
#                                EPI = "#E41A1C",
#                                "GEN+EPI" = "#4DAF4A")) +
#   theme_bw()
# 
# 
# ggplot(results_dt_bp, aes(FeatureSpace, ROC_AUC_mean, fill = FeatureSpace)) +
#   geom_violin(alpha = 0.4, trim = FALSE) +
#   # geom_boxplot(width = 0.15, outlier.shape = NA) +
#   geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
#   facet_grid(DSM ~ Cancer) +
#   scale_fill_manual(values = c(GEN = "#377EB8",
#                                EPI = "#E41A1C",
#                                "GEN+EPI" = "#4DAF4A")) +
#   theme_bw()
# 
# 
# ggplot(results_dt_bp, aes(Learner, PR_AUC_mean, fill = Learner)) +
#   # geom_violin(alpha = 0.4, trim = FALSE) +
#   geom_boxplot(width = 0.15, outlier.shape = NA) +
#   # geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
#   facet_grid(DSM ~ FeatureSpace) +
#   theme_bw()
# 
# 
# ggplot(results_dt_bp, aes(Learner, PR_AUC_mean, group = interaction(Cancer, DSM, FeatureModel))) +
#   geom_line(alpha = 0.2) +
#   geom_point(alpha = 0.5) +
#   facet_wrap(~ FeatureSpace)
# 
# 
# ggplot(results_dt_bp, aes(Learner, PR_AUC_mean)) +
#   geom_boxplot() +
#   geom_point(aes(colour = Cancer), alpha = 0.4, position = position_jitter(width = 0.1)) +
#   facet_grid(DSM ~ FeatureSpace) +
#   theme_bw()

# ggplot(results_dt_bp %>% filter(Learner == "XGB"), aes(FeatureSpace, PR_AUC_mean, fill = FeatureSpace)) +
#   geom_violin(alpha = 0.4, trim = FALSE) +
#   geom_boxplot(width = 0.15, outlier.shape = NA) +
#   # geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
#   facet_grid(DSM ~ Cancer) +
#   scale_fill_manual(values = c(GEN = "#377EB8",
#                                EPI = "#E41A1C",
#                                "GEN+EPI" = "#4DAF4A")) +
#   labs(title = "XGB") +
#   theme_bw()
# 
# ggplot(results_dt_bp %>% filter(Learner == "EN"), aes(FeatureSpace, PR_AUC_mean, fill = FeatureSpace)) +
#   geom_violin(alpha = 0.4, trim = FALSE) +
#   geom_boxplot(width = 0.15, outlier.shape = NA) +
#   # geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
#   facet_grid(DSM ~ Cancer) +
#   scale_fill_manual(values = c(GEN = "#377EB8",
#                                EPI = "#E41A1C",
#                                "GEN+EPI" = "#4DAF4A")) +
#   labs(title = "EN") +
#   theme_bw()
# 
# ggplot(results_dt_bp %>% filter(Learner == "RF"), aes(FeatureSpace, PR_AUC_mean, fill = FeatureSpace)) +
#   geom_violin(alpha = 0.4, trim = FALSE) +
#   geom_boxplot(width = 0.15, outlier.shape = NA) +
#   # geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
#   facet_grid(DSM ~ Cancer) +
#   scale_fill_manual(values = c(GEN = "#377EB8",
#                                EPI = "#E41A1C",
#                                "GEN+EPI" = "#4DAF4A")) +
#   labs(title = "RF") +
#   theme_bw()



