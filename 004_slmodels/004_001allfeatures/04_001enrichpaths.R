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
suppressPackageStartupMessages(library(arrow))

### ... Parallelization # registerDoParallel(120) #120
ncores <- as.numeric(Sys.getenv("SLURM_CPUS_PER_TASK"))
if (is.na(ncores)) { ncores <- parallel::detectCores() } 
registerDoParallel(ncores)

### ... Output directories
fullpath <- file.path(path, "004_slmodels", cancer_type, "01_features_results", "PATHS")
dir.create(fullpath, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(fullpath, "enrich"), recursive = TRUE, showWarnings = FALSE)

### ... Setup summary message
message("Run info:")
message("Cancer: ", cancer_type)
message("Feature: ENRICH")
message(sprintf("Parallel backend: %d cores", ncores))





## 1. Loading data ----
### ... CRGs
hs_crgs <- readRDS(sprintf("%s/002_input_data/crgs_dec22.rds",path))
hs_crgs <- unique(hs_crgs$ENSEMBL)

### ... Expression data
normexpr_data_all <- 
  fread(sprintf("%s/001_preprocessed_data/%s/Expression/expr_normtpms_primary_%s.tsv",path,cancer_type,cancer_type)) %>%
  dplyr::rename("ENSEMBL" = "V1")

### ... CRGs complexes data
genesets <- readRDS(sprintf("%s/002_input_data/datafiles/crgs/crgs_paths.rds",path))



## 2. Preparing data ----
all_genes <- unique(c(normexpr_data_all$ENSEMBL, hs_crgs))

genesets_list <- strsplit(genesets[[2]], ",")
names(genesets_list) <- genesets$Set

universe <- unique(all_genes)
N <- length(universe)

genesets_list <- lapply(genesets_list, function(x) intersect(x, universe))
pathway_sizes <- lengths(genesets_list)

# hs_crgs <- hs_crgs[1:20]

foreach(i = seq_along(hs_crgs), .export = c("hs_crgs", "universe", "genesets_list", "pathway_sizes", "N", "fullpath"),
        .packages = c("data.table", "arrow")) %dopar% {
  
          gene1 <- hs_crgs[i]
          message("Starting ", gene1)
          
          res <- lapply(universe, function(gene2){
            pair <- c(gene1, gene2)
            
            pathway_scores <- lapply(names(genesets_list), function(pathway){
              
              pathway_genes <- genesets_list[[pathway]]
              
              K <- pathway_sizes[[pathway]]
              k <- sum(pair %in% pathway_genes)
              
              pval <- phyper(k - 1, K, N - K, 2, lower.tail = FALSE)
              
              out <- c(# pvalue = pval,
                log10p = -log10(pmax(pval, 1e-300)), overlap = k)
              
              names(out) <- paste0(c(#"enrich_",
                "log10pval_enrich_", "overlap_"), pathway)
      
              out
              })
            
            pathway_scores <- unlist(pathway_scores)
            cbind(data.table(CRG = gene1, Gene2 = gene2),
                  as.data.table(as.list(pathway_scores)))
            })
          
          result <- rbindlist(res, fill = TRUE)
          
          ## 4. Saving data ----
          message("Writing ", gene1)
          write_parquet(result, sprintf("%s/enrich/%s.parquet", fullpath, gene1))
          
          message("Done ", gene1)
          NULL
          }





