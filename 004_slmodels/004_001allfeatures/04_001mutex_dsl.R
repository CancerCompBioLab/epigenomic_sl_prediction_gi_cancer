## 0. Setup, libraries, functions ----
### ... Paths
path <- here::here()
path_scripts <- file.path(path, "000_scripts/004_slmodels/004_001allfeatures")

### ... Functions
source(file.path(path_scripts, "04_000functions_01allfeatures.R"))

### ... Input arguments
cancer_type <- params$cancer

### ... Libraries
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(foreach))
suppressPackageStartupMessages(library(doParallel))

### ... Parallelization
ncores <- as.numeric(Sys.getenv("SLURM_CPUS_PER_TASK"))
if (is.na(ncores)) { ncores <- parallel::detectCores() } 
registerDoParallel(ncores)  # registerDoParallel(400) #60

### ... Output directories
fullpath <- file.path(path, "004_slmodels", cancer_type, "01_features_results", "MUTEX")
dir.create(fullpath, recursive = TRUE, showWarnings = FALSE)

### ... Setup summary message
message("Run info:")
message("Cancer: ", cancer_type)
message("Feature: dslMUTEX")
message(sprintf("Parallel backend: %d cores", ncores))





## 1. Loading data ----
### ... CRGs
hs_crgs <- readRDS(sprintf("%s/002_input_data/crgs_dec22.rds",path))
hs_crgs <- unique(hs_crgs$ENSEMBL)

### ... Expression data
rawexpr_data_all <- 
  fread(sprintf("%s/001_preprocessed_data/%s/Expression/expr_rawcounts_primary_%s.tsv",path,cancer_type,cancer_type)) %>%
  dplyr::rename("ENSEMBL" = "V1")

### ... Muts data
muts_data_all <- fread(sprintf("%s/002_input_data/%s/snv_complete_bm_%s.tsv",path,cancer_type,cancer_type)) %>%
  dplyr::rename("ENSEMBL" = "V1")

### ... CNV data
loss_data_all <- fread(sprintf("%s/002_input_data/%s/loss_complete_bm_%s.tsv",path,cancer_type,cancer_type)) %>%
  dplyr::rename("ENSEMBL" = "V1")

gain_data_all <- fread(sprintf("%s/002_input_data/%s/gain_complete_bm_%s.tsv",path,cancer_type,cancer_type)) %>%
  dplyr::rename("ENSEMBL" = "V1")



## 2. Preparing data ----
### ... 2.1. Genes: intersection of CRGs and all expressed genes ----
all_genes <- unique(c(rawexpr_data_all$ENSEMBL, hs_crgs))

### ... 2.2. Omics data ----
muts_data <- muts_data_all %>% filter(ENSEMBL %in% all_genes) %>% select(any_of(colnames(rawexpr_data_all)))
loss_data <- loss_data_all %>% filter(ENSEMBL %in% all_genes) %>% select(any_of(colnames(rawexpr_data_all)))
gain_data <- gain_data_all %>% filter(ENSEMBL %in% all_genes) %>% select(any_of(colnames(rawexpr_data_all)))

rawexpr_data <- rawexpr_data_all %>% filter(ENSEMBL %in% all_genes) %>% column_to_rownames("ENSEMBL")



## 3. Running MUTEX ----
### ... DiscoverSL: hypergeometric test
dslmutex <- foreach(i = seq_along(hs_crgs), .combine = rbind, .chunksize = 10) %dopar% { # length(hs_crgs)
  mutexMut <- dsl_MUTEX(hs_crgs[i], colname = "mutexMut", eventdata = muts_data, genes2 = all_genes)
  mutexGain <- dsl_MUTEX(hs_crgs[i], colname = "mutexGain", eventdata = gain_data, genes2 = all_genes)
  mutexLoss <- dsl_MUTEX(hs_crgs[i], colname = "mutexLoss", eventdata = loss_data, genes2 = all_genes)
  
  list(mutexMut, mutexGain, mutexLoss) %>% bind_rows() %>% group_by(CRG, Gene2) %>%
    summarise(across(everything(), ~ dplyr::first(na.omit(.))), .groups = "drop")
  
  }





## 4. Saving data ----
saveRDS(dslmutex, sprintf("%s/dslmutex_%s.rds",fullpath,cancer_type))



