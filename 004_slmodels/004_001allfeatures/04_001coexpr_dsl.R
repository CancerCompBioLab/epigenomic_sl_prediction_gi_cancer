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
registerDoParallel(ncores) # registerDoParallel(58) #60

### ... Output directories
fullpath <- file.path(path, "004_slmodels", cancer_type, "01_features_results", "COEXPR")
dir.create(fullpath, recursive = TRUE, showWarnings = FALSE)

### ... Setup summary message
message("Run info:")
message("Cancer: ", cancer_type)
message("Feature: dslCOEXPR")
message(sprintf("Parallel backend: %d cores", ncores))





## 1. Loading data ----
### ... CRGs
hs_crgs <- readRDS(sprintf("%s/002_input_data/crgs_dec22.rds",path))
hs_crgs <- unique(hs_crgs$ENSEMBL)

### ... Expression data
normexpr_data_all <-
  fread(sprintf("%s/001_preprocessed_data/%s/Expression/expr_normtpms_primary_%s.tsv",path,cancer_type,cancer_type)) %>%
  dplyr::rename("ENSEMBL" = "V1")



## 2. Preparing data ----
### ... Genes: intersection of CRGs and all expressed genes
all_genes <- unique(c(normexpr_data_all$ENSEMBL, hs_crgs))
normexpr_data <- normexpr_data_all %>% filter(ENSEMBL %in% all_genes)



## 3. Running COEXPR ----
### ... DiscoverSL: Pearson correlation
dslcoexpr <- foreach(i = seq_along(hs_crgs), .combine = rbind) %dopar% {
  dsl_COEXPR(hs_crgs[i], exprdata = normexpr_data)
  }
  




## 4. Saving data ----
saveRDS(dslcoexpr, sprintf("%s/dslcoexpr_%s.rds",fullpath,cancer_type))



