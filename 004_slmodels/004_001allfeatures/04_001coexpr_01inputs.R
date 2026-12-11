## 0. Setup, libraries, functions ----
### ... Paths
path <- here::here()
path_scripts <- file.path(path, "000_scripts/004_slmodels/004_001allfeatures")

### ... Input arguments
cancer_type <- params$cancer

### ... Libraries
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(foreach))
suppressPackageStartupMessages(library(doParallel))

### ... Output directories
fullpath <- file.path(path, "004_slmodels", cancer_type, "01_features_results", "COEXPR", "aracne_inputs")
dir.create(fullpath, recursive = TRUE, showWarnings = FALSE)

### ... Setup summary message
message("Run info:")
message("Cancer: ", cancer_type)
message("Feature: COEXPR (ARACNe inputs)")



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
normexpr_data <- normexpr_data_all %>% filter(ENSEMBL %in% all_genes) %>% arrange(ENSEMBL)


### ... ARACNe input preparation: mutual information-based network inference
### ... Targets and regulators expression
###       -t: list of regulators. CRGs
###       -e: regulators expression. CRGs
###       -d: targets expression. Non-CRGs
  
#### 2.1. -e: Expression cancer type data CRGs ----
expr_data_crgs <- normexpr_data %>% filter(ENSEMBL %in% hs_crgs)

#### 2.2. -d: Expression cancer type data non-CRGs ----
expr_data <- normexpr_data ## %>% filter(!(ENSEMBL %in% hs_crgs)) If I remove CRGs, I exclude CRG-CRG pairs
  
  


  
## 3. Saving data ----
### ... -t
write.table(expr_data_crgs$ENSEMBL,
            sprintf("%s/crgs_%s.txt", fullpath, cancer_type), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

### ... -e
write.table(expr_data_crgs,
            sprintf("%s/expr_crgs_%s.txt", fullpath, cancer_type), sep = "\t", quote = FALSE, row.names = FALSE)

### ... -d
write.table(expr_data,
            sprintf("%s/expr_%s.txt", fullpath, cancer_type), sep = "\t", quote = FALSE, row.names = FALSE)

message("Now run ARACNE: 04_001coexpr_02bootstrap.sh")

