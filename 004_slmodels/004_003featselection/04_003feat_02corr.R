## 0. Setup, libraries, functions ----
### ... Paths
path <- here::here()
path_scripts <- file.path(path, "000_scripts/004_slmodels/004_003featselection")

### ... Functions
source(file.path(path_scripts, "04_000functions_03featselection.R"))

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

### ... Input/Output directories
inputpath <- file.path(path, "004_slmodels", cancer_type, "02_dsmfeatures")
run_path <- build_feature_path(base_path = path, cancer_type = cancer_type, method = "corr_global")

### ... Set values
set.seed(200)
cor_cutoff <- 0.9

### ... Setup summary message
message("Running CORR feature screening:")
message("Cancer: ", cancer_type)




## 1. Loading data ----
dsmfeatlabels <- readRDS(file.path(inputpath, paste0("DSMallfeats_", includeSR, cancer_type, ".rds")))
mutexcombinations <- readRDS(file.path(path, "004_slmodels", "datafiles", "mutex_combinations.rds")) %>% setDT()

mutexcombinations[, ("Var1_omics") := (str_count(Var1_m, "_")+1)]
mutexcombinations[, ("Var2_omics") := (str_count(Var2_m, "_")+1)]
mutexcombinations[, ("Number_omics") := (sprintf("%s-%s",Var1_omics,Var2_omics))]



## 2. Preparing data ----
feature_families <- list(
  DEA = c("deaGain","deaLoss","deaLossMet","deaMet","deaMut","deaMutLoss","deaMutMet","deaMutMetLoss"),
  MUTEX = mutexcombinations$Comparison,
  PATH = c("pathsKR", "pathsCP", "pathscrgs", "pathsCPcrgs", "pathsKRcrgs",
           "pathsKEGG", "pathsKEGG_MED", "pathsREACTOME", "pathsPID", "pathsBIOCARTA", "pathsWP",
           "pathsKEGGcrgs", "pathsKEGG_MEDcrgs", "pathsREACTOMEcrgs", "pathsPIDcrgs",
           "pathsBIOCARTAcrgs", "pathsWPcrgs"),
  ATAC = c("ATACseqGI","ATACseqPANCAN"),
  COEXPR = "correlexpr")


feature_family_map <- build_feature_family_map(feature_families)
allfeatures <- unique(unlist(feature_families))



## 3. Running correlation clustering ----
message("Running correlation")

### ... Keep only features that exist
valid_features <- intersect(allfeatures, names(dsmfeatlabels))
X <- as.matrix(dsmfeatlabels[, ..valid_features])

### ... Remove constant features
keep <- apply(X, 2, function(x) sd(x, na.rm = TRUE) > 0)
X <- X[, keep, drop = FALSE]

## Correlation clustering
cor_mat <- cor(X, method = "spearman", use = "pairwise.complete.obs")
dist_mat <- as.dist(1 - abs(cor_mat))
hc <- hclust(dist_mat, method = "average")

clusters <- split(colnames(X), cutree(hc, h = 1 - cor_cutoff))



## 4. Splitting cluster by family ----
### ... If different families cluster together, split by family to select the best feature per family
message("Splitting clusters by family")
fam_lookup <- setNames(feature_family_map$family, feature_family_map$feature)

clusters_split <- list()

for (cid in names(clusters)) {
  
  cl <- clusters[[cid]]
  fams <- fam_lookup[cl]
  fams[is.na(fams)] <- "UNKNOWN"
  
  for (fam in unique(fams)) {
    sub <- cl[fams == fam]
    clusters_split[[paste(cid, fam, sep = "_")]] <- sub
    }
  }



## 5. Selecting representative features ----
message("Selecting representative features")

select_representative <- function(feats, df, mutex_metadata) {
  
  ### ... 5.1. Omics complexity ----
  ### ... Calculate the complexity
  if (length(feats) == 1) return(feats)
  
  complexity <- sapply(feats, compute_feature_complexity, mutex_metadata = mutex_metadata)
  
  ### ... Keep the simplest (less omics, less data, less running time)
  min_comp <- min(complexity, na.rm = TRUE)
  candidates <- feats[complexity == min_comp]
  
  if (length(candidates) == 1) return(candidates)
  
  ### ... 5.2. Correlation score ----
  ### ... Among equally simple features, select the most representative
  
  scores <- sapply(candidates, function(f) {
    suppressWarnings(abs(cor(df[[f]], df$myclass, method = "spearman", use = "pairwise.complete.obs")))
    })

  scores[!is.finite(scores)] <- NA
  
  ### ... Fallback if all NA
  if (all(is.na(scores))) {
    return(candidates[1])
  }
  
  candidates[which.max(scores)]
}

selected_features <- unique(unlist(
  lapply(clusters_split, select_representative, df = dsmfeatlabels, mutex_metadata = mutexcombinations)))
  

saveRDS(list(selected_features = selected_features,
             clusters = clusters_split,
             cor_cutoff = cor_cutoff,
             cor_mat = cor_mat,
             hc = hc),
        file.path(run_path, paste0("global_corr_features_", includeSR, cancer_type, ".rds")))

## 6. Clean environment ----
gc()


# c("pathsCP","pathsCPcrgs","pathscrgs","dSL_pathsdSL"),
