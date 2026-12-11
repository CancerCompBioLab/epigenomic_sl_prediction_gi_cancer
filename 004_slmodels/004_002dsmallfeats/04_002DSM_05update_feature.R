## 0. Setup, libraries, functions ----
### ... Paths
path <- here::here()
path_scripts <- file.path(path, "000_scripts/004_slmodels/004_002dsmallfeats")

### ... Functions
source(file.path(path_scripts, "04_000functions_02dsmallfeats.R"))

### ... Input arguments
args <- commandArgs(trailingOnly = TRUE)
params <- parse_args(args, required = c("cancer", "feature"))

cancer_type <- params$cancer
useSR <- isTRUE(params$sr)
includeSR <- if (useSR) "SR_" else ""
feature_block <- params$feature

### ... Libraries
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(ranger))
suppressPackageStartupMessages(library(arrow))

### ... Input/Output directories
inputpath <- file.path(path, "004_slmodels", cancer_type)
fullpath <- file.path(inputpath, "02_dsmfeatures")
dir.create(fullpath, recursive = TRUE, showWarnings = FALSE)

### ... Set values
set.seed(200)
meta_cols <- c("CRG","Gene2","ENSEMBLpair","myclass", paste0("DSM23_CV",1:5), paste0("DSM1_CV",1:5))
cols <- c("deaMut", "deaMet", "deaLoss", "deaMutMet", "deaMutLoss", "deaMutMetLoss", "deaLossMet", "deaGain", 
          "mutexGain", "mutexLoss", "mutexMut",
          "pathsKR", "pathsCP", "pathscrgs", "pathsCPcrgs", "pathsKRcrgs",
          "pathsKEGG", "pathsKEGG_MED", "pathsREACTOME", "pathsPID", "pathsBIOCARTA", "pathsWP",
          "pathsKEGGcrgs", "pathsKEGG_MEDcrgs", "pathsREACTOMEcrgs", "pathsPIDcrgs",
          "pathsBIOCARTAcrgs", "pathsWPcrgs",
          "correlexpr", "ATACseqGI", "ATACseqPANCAN")





## 1. Loading data ----
### ... MUTEX combinations and existing DSM feature table
mutexcombinations <- readRDS(file.path(path, "004_slmodels", "datafiles", "mutex_combinations.rds")) %>% setDT()
dsmfeatlabels <- readRDS(file.path(fullpath, paste0("DSMallfeats_", includeSR, cancer_type, ".rds")))

### ... Define columns of interest ---
mutexcols <- c(paste0("log10_pval_", mutexcombinations$Comparison))
log10_cols <- c(sprintf("log10_pval_%s", cols), mutexcols)
allcols <- c("CRG", "Gene2", log10_cols)
featcols <- str_replace(allcols,"^log10_pval_","")[-c(1:2)]


## 2. Preparing data ----
new_block <- readRDScols(paste0("/", feature_block), cols = allcols, path = inputpath) %>%
  rename_all(~str_replace(.,"^log10_pval_",""))

stopifnot(nrow(new_block) > 0)
stopifnot(all(c("CRG","Gene2","ENSEMBLpair") %in% names(new_block)))

message("Updating feature block: ", feature_block)
message("Columns found: ", paste(setdiff(names(new_block), c("CRG","Gene2","ENSEMBLpair")), collapse = ", "))



## 3. Running ----
acc <- replace_feature_block(dsmfeatlabels, new_block)

stopifnot(!any(duplicated(acc[, .(CRG, Gene2, ENSEMBLpair)])))

bad_cols <- names(acc)[grepl("\\.x$|\\.y$", names(acc))]
stopifnot(length(bad_cols) == 0)


feature_cols <- setdiff(names(acc), meta_cols)

acc[, (feature_cols) :=
      lapply(.SD, function(x) fifelse(is.na(x), 0, x)),
    .SDcols = feature_cols]

setcolorder(acc, c(meta_cols, feature_cols))





## 4. Saving data ----
message("Saving data")

old_file <- file.path(fullpath, paste0("DSMallfeats_", includeSR, cancer_type, ".rds"))
backup_file <- file.path(fullpath, paste0("DSMallfeats_backup_", includeSR, cancer_type, ".rds"))

if (!file.exists(backup_file)) {
  file.copy(old_file, backup_file)
  message("Backup created:")
  message(backup_file)
  }

saveRDS(acc, old_file)

message("Updated feature table written:")
message(old_file)




