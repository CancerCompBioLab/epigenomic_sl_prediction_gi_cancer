## 0. Setup, libraries, functions ----
### ... Paths
path <- here::here()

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
suppressPackageStartupMessages(library(gt))

### ... Functions
source(file.path(path, "004_slmodels", "04_000functions_04models.R"))
source(file.path(path, "004_slmodels", "00_colors.R"))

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

### ... Variables and Evaluation metrics
cancers   <- c("HNSC","ESCA_AC","ESCA_SCC","STAD","LIHC","CHOL","PAAD","COAD","READ","COADREAD")
approach  <- c("FULL", "CORR", "FEATEX", "EPIVALUE", "EPIGEN")
models    <- c("FULL", "CORR")
weights   <- c("notW","W2","W5","W10")
dsms      <- c("DSM1","DSM2","DSM3")
learners  <- c("EN","RF","XGB")

group_cols <- c("Global models"               = "#009E73",
                "Feature-family models"       = "#2C7FB8",
                "Genomic / Epigenomic models" = "#5E60CE",
                "EPI augmentation models"     = "#CC79A7")

measures_mlr3 <- list(msr("classif.acc"), msr("classif.auc"), msr("classif.prauc"),
                      msr("classif.precision", average = "macro"),
                      msr("classif.recall", average = "macro"),
                      msr("classif.fbeta", beta = 1, average = "macro"))

msr_names <- c("Accuracy", "ROC_AUC", "PR_AUC",
               "Precision_macro", "Recall_macro", "F1_macro")


### ... Set values
set.seed(200)
thresholds <- seq(0.05, 0.9, by = 0.01)
theme_set(theme_sl())

### ... Parallelization
nworkers <- min(5, parallelly::availableCores())
doParallel::registerDoParallel(nworkers)
message("Workers: ", nworkers)





## 1. Feature definitions ----------------------------------------------------------------------------------------------
### ... 1.1. Baseline and family-based ----
mutexcombinations <- readRDS(file.path(path, "004_slmodels", "datafiles", "mutex_combinations.rds")) %>% setDT()
mutexcombinations[, ("Var1_omics") := (str_count(Var1_m, "_")+1)]
mutexcombinations[, ("Var2_omics") := (str_count(Var2_m, "_")+1)]
mutexcombinations[, ("Number_omics") := (sprintf("%s-%s",Var1_omics,Var2_omics))]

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

### ... 1.2. Genomic and Epigenomic features ----
### ... A. Epigenomic
DEA_met <- grep("Met", feats_DE, value = TRUE)
MUTEX_met <- grep("met", mutexcombinations$Comparison, value = TRUE)
PATH_crg <- "pathscrgs"
ATAC <- c("ATACseqGI", "ATACseqPANCAN")

### ... B. Genomic
DEA_nomet <- setdiff(feats_DE, DEA_met)
MUTEX_nomet <- mutexcombinations[!grepl("met", Comparison), Comparison]

### ... C. Pathways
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

### ... D. Transcriptomics
COEXPR <- "correlexpr"

MUTEX_metexpr <- mutexcombinations[grepl("met", Comparison) & grepl("over|under", Comparison), Comparison]
MUTEX_no_metexpr <- mutexcombinations[!grepl("met", Comparison) & grepl("over|under", Comparison), Comparison]



## 2. Model definitions ------------------------------------------------------------------------------------------------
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


## 3. Loading and aggregating model results ----------------------------------------------------------------------------
### ... 3.1. All model runs ----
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

### ... 3.2. Selecting last completed model runs ----
metadata_latest <- metadata_dt[complete == TRUE][order(-timestamp), .SD[1], by = .(Cancer, DSM, Approach, FeatureModel, Learner, Weight)]

runs_latest <- all_runs[basename(all_runs) %in% metadata_latest$run_id]

### ... 3.3. Aggregating results ----
summary_dt <- rbindlist(lapply(runs_latest, read_summary_only), fill = TRUE)
summary_dt_noweights <- summary_dt[Weight == "notW"]
summary_dt_noweights[, ApproachLabel := fifelse(Approach == "CORR", "NORED", Approach)]



## 4. Model catalogs ---------------------------------------------------------------------------------------------------
### ... 4.1. Feature-family ----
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

### ... 4.2. Genomic and Epigenomic ----
epigen_catalog <- data.table(FeatureModel = unique(summary_dt_noweights[Approach == "EPIGEN", FeatureModel]))
epigen_catalog[, Catalog := "EPIGEN"]

epigen_catalog[, Class := fcase(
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

### ... 4.3. Epigenomic augmentation ----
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

### ... 4.4. Global models ----
global_catalog <-   data.table(FeatureModel = c("FULL", "CORR"), Catalog = "GLOBAL",
                               Class = "Global models", ClassLabel = "Global models",
                               Omics = "Methylation + Expression + PATHS + PATHS-CRGs + CRGs + ATAC + Coexpression",
                               Features = "Methylation + Expression + PATHS + PATHS-CRGs + CRGs + ATAC + Coexpression",
                               Label = c("FULL", "NORED"),
                               ShortLabel = c("FULL", "NORED"),
                               Description = c("Complete feature space", "Correlation-filtered feature space"),
                               Order = c(-2L, -1L), OrderFam = c(-2L, -1L))

### ... 4.5. Catalog combination and classification ----
common_cols <- Reduce(intersect,
                      list(names(global_catalog), names(featex_catalog), names(epigen_catalog), names(epivalue_catalog)))

model_catalog <- rbindlist(lapply(list(global_catalog, featex_catalog, epigen_catalog, epivalue_catalog),
                                  function(x) x[, ..common_cols]),
                           use.names = TRUE)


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

