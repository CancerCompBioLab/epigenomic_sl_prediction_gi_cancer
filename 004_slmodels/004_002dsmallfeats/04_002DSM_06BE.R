## 0. Setup, libraries, functions ----
### ... Paths
path <- here::here()
path_scripts <- file.path(path, "000_scripts/004_slmodels/004_002dsmallfeats")

### ... Functions
source(file.path(path_scripts, "04_000functions_02dsmallfeats.R"))

### ... Input arguments
args <- commandArgs(trailingOnly = TRUE)
params <- parse_args(args, required = c("cancer"))

cancer_type <- params$cancer
useSR <- isTRUE(params$sr)
includeSR <- if (useSR) "SR_" else ""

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
dsmsplit_BE <- readRDS(file.path(fullpath, paste0("BE/DSMsplits_BE_", includeSR, cancer_type, ".rds")))

### ... Define columns of interest ---
dsm_cols <- grep("^DSM", names(dsmsplit_BE), value = TRUE)



## 2. Running data ----
dsmfeatlabels_BE <- copy(dsmfeatlabels)
dsmfeatlabels_BE[, (dsm_cols) := NULL]
dsmfeatlabels_BE <- merge(dsmfeatlabels_BE, dsmsplit_BE, all = FALSE)

### ... Checking ---
nrow(dsmsplit_BE)
nrow(dsmfeatlabels_BE)

sum(!dsmsplit_BE$ENSEMBLpair %in% dsmfeatlabels$ENSEMBLpair)





## 4. Saving data ----
message("Saving data")

if (!file.exists(file.path(fullpath, paste0("BE/DSMallfeats_BE_", includeSR, cancer_type, ".rds")))) {
  saveRDS(dsmfeatlabels_BE, file.path(fullpath, paste0("BE/DSMallfeats_BE_", includeSR, cancer_type, ".rds")))
  }




