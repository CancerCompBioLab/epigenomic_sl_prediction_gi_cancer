## 0. Setup, libraries, functions ----
### ... Paths
path <- here::here()
path_scripts <- file.path(path, "000_scripts/004_slmodels/004_001allfeatures")

### ... Input arguments
cancer_type <- params$cancer

### ... Functions
source(file.path(path_scripts, "04_000functions_01allfeatures.R"))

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
fullpath <- file.path(path, "004_slmodels", cancer_type, "01_features_results", "PATHS")
dir.create(fullpath, recursive = TRUE, showWarnings = FALSE)

### ... Setup summary message
message("Run info:")
message("Cancer: ", cancer_type)
message("Feature: PATHS")
message("Interpretability: CRG complex")
message(sprintf("Parallel backend: %d cores", ncores))





## 1. Loading data ----
### ... CRGs
hs_crgs <- readRDS(sprintf("%s/002_input_data/crgs_dec22.rds",path))
hs_crgs <- unique(hs_crgs$ENSEMBL)

### ... Expression data
normexpr_data_all <- 
  fread(sprintf("%s/001_preprocessed_data/%s/Expression/expr_normtpms_primary_%s.tsv",path,cancer_type,cancer_type)) %>%
  dplyr::rename("ENSEMBL" = "V1")

### ... CRGs data
genesets <- readRDS(sprintf("%s/002_input_data/datafiles/crgs/crgs_paths.rds",path))



## 2. Preparing data ----
all_genes <- unique(c(normexpr_data_all$ENSEMBL, hs_crgs))
normexpr_data <- normexpr_data_all %>% filter(ENSEMBL %in% all_genes)
genes_list <- strsplit(genesets[[2]], ",")
names(genes_list) <- genesets$Set

gene2paths_map <- lapply(all_genes, function(g) {
  names(genes_list)[sapply(genes_list, function(set) g %in% set)]
  })

names(gene2paths_map) <- all_genes

all_paths <- names(genes_list)

## 3. Running PATHS ----
results <- foreach(i = seq_along(hs_crgs), .combine = 'rbind', .packages = c("data.table")) %dopar% {
  
  gene1 <- hs_crgs[i]
  
  paths_g1 <- gene2paths_map[[gene1]]
  N <- length(all_paths)
  
  res_list <- lapply(all_genes, function(g2) {
    
    paths_g2 <- gene2paths_map[[g2]]
    
    shared <- intersect(paths_g1, paths_g2)
    k <- length(shared)
    
    if (k == 0) return(NULL) # most pairs will not share a path (CRG complex)
    
    K <- length(paths_g1)
    n <- length(paths_g2)
    
    # global p-value
    p_global <- if (K > 0 && n > 0 && k > 0) {
      phyper(k - 1, K, N - K, n, lower.tail = FALSE)
    } else NA_real_
    
    # pathway contributions
    path_res <- lapply(shared, function(p) {
      
      paths_g1_loo <- setdiff(paths_g1, p)
      paths_g2_loo <- setdiff(paths_g2, p)
      
      K2 <- length(paths_g1_loo)
      n2 <- length(paths_g2_loo)
      k2 <- length(intersect(paths_g1_loo, paths_g2_loo))
      
      p_loo <- if (K2 > 0 && n2 > 0 && k2 > 0) {
        phyper(k2 - 1, K2, N - K2, n2, lower.tail = FALSE)
      } else NA_real_
      
      data.table(
        pathway = p,
        delta_logp = if (!is.na(p_global) & !is.na(p_loo)) {
          -log10(pmax(p_global, 1e-300)) - -log10(pmax(p_loo, 1e-300))
        } else NA_real_
      )
    })
    
    path_res_dt <- if (length(path_res) > 0) rbindlist(path_res) else data.table()
    
    data.table(
      CRG = gene1,
      Gene2 = g2,
      n_shared = k,
      pathways = if (k > 0) paste(shared, collapse = ";") else NA_character_,
      pval_global = p_global,
      log10_pval_global = if (!is.na(p_global)) -log10(pmax(p_global, 1e-300)) else NA_real_,
      pathway_contrib = if (nrow(path_res_dt) > 0) {
        paste(sprintf("%s:%.3f", path_res_dt$pathway, path_res_dt$delta_logp), collapse = ";")
      } else NA_character_
    )
    
  })
  
  rbindlist(res_list)
}


sharedpaths <- results[, .(CRG, Gene2, n_shared, pathways)]

pathcontrib <- results[, .(
  CRG, Gene2,
  pval_global,
  log10_pval_global,
  pathway_contrib
)]



## 4. Saving data ----
saveRDS(sharedpaths, sprintf("%s/sharedpaths_%s.rds",fullpath,cancer_type))
saveRDS(pathcontrib, sprintf("%s/pathscontrib_%s.rds",fullpath,cancer_type))




