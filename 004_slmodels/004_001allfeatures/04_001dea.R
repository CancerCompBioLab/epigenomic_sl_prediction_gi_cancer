## 0. Setup, libraries, functions ----
### ... Paths
path <- here::here()
path_scripts <- file.path(path, "000_scripts/004_slmodels/004_001allfeatures")

### ... Functions
source(file.path(path_scripts, "04_000functions_01allfeatures.R"))

### ... Input arguments
feat <- params$feature
cancer_type <- params$cancer
event1 <- params$event
mutdsl <- params$mode
if (is.na(mutdsl))
  mutdsl <- ""

if (!(feat %in% c("dslDEA", "DEA"))) {
  stop("Invalid feature: ", feat)
  }

### ... Libraries
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(foreach))
suppressPackageStartupMessages(library(doParallel))

### ... Parallelization
ncores <- as.numeric(Sys.getenv("SLURM_CPUS_PER_TASK"))
if (is.na(ncores)) { ncores <- parallel::detectCores() } 
registerDoParallel(ncores)

### ... Output directories
fullpath <- file.path(path, "004_slmodels", cancer_type, "01_features_results", "DEA")
dir.create(fullpath, recursive = TRUE, showWarnings = FALSE)

### ... Setup summary message
message("Run info:")
message("Cancer: ", cancer_type)
message("Feature: ", feat)
message("Event: ", event1)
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

### ... Methyl data
met_data_all <- fread(sprintf("%s/002_input_data/%s/met_complete_bm_%s.tsv",path,cancer_type,cancer_type)) %>%
  dplyr::rename("ENSEMBL" = "V1")



## 2. Preparing data ----
### ... 2.1. Genes: intersection of CRGs and all expressed genes ----
all_genes <- unique(c(rawexpr_data_all$ENSEMBL, hs_crgs))

### ... 2.2. Omics data ----
muts_data <- muts_data_all %>% filter(ENSEMBL %in% all_genes) %>% select(any_of(colnames(rawexpr_data_all)))

if (feat == "dslDEA") {
  rawexpr_data <- rawexpr_data_all %>% filter(ENSEMBL %in% all_genes) %>% column_to_rownames("ENSEMBL")
  
  } else if (feat == "DEA") {
    loss_data <- loss_data_all %>% filter(ENSEMBL %in% all_genes) %>% select(any_of(colnames(rawexpr_data_all)))
    gain_data <- gain_data_all %>% filter(ENSEMBL %in% all_genes) %>% select(any_of(colnames(rawexpr_data_all)))
    met_data <- met_data_all %>% filter(ENSEMBL %in% all_genes) %>% select(any_of(colnames(rawexpr_data_all)))
    
    rawexpr_data <- rawexpr_data_all %>% filter(ENSEMBL %in% all_genes)
    }



## 3. Running DEA ----
### ... Compute pairwise DEA features for each CRG against all genes

if (feat == "dslDEA") {
  ### ... 3.1. DiscoverSL: edgeR-based ----
  
  dsldea <- foreach(i = seq_along(hs_crgs), .combine = rbind) %dopar% {
    dsl_DEA(hs_crgs[i], exprdata = rawexpr_data)
    }
  
  } else if (feat == "DEA") {
    ### ... 3.2. Custom DEA: Wilcoxon-based ----

    deawx <- foreach(i = seq_along(hs_crgs), .combine = rbind) %dopar% { # 1:length(hs_crgs)
      wcoxt_DEA(gene1 = hs_crgs[i], event1 = event1, mutdsl = mutdsl, exprdata = rawexpr_data)
      }
    }





## 4. Saving data ----
if (feat == "dslDEA") {
  saveRDS(dsldea, sprintf("%s/dsldea_%s.rds",fullpath,cancer_type))
  
  } else if (feat == "DEA") {
    saveRDS(deawx, sprintf("%s/mlrdea_%s%s_%s.rds",fullpath,event1,mutdsl,cancer_type))
    }

