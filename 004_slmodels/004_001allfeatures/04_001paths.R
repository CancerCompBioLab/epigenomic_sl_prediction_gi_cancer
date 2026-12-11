## 0. Setup, libraries, functions ----
### ... Paths
path <- here::here()
path_scripts <- file.path(path, "000_scripts/004_slmodels/004_001allfeatures")

### ... Input arguments
cancer_type <- params$cancer
setpaths <- params$event

if (is.na(setpaths))
  setpaths <- "crgs"

### ... Functions
source(file.path(path_scripts, "04_000functions_01allfeatures.R"))

### ... Libraries
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(foreach))
suppressPackageStartupMessages(library(doParallel))

### ... Parallelization # registerDoParallel(120) #120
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
message("Mode:", setpaths)
message(sprintf("Parallel backend: %d cores", ncores))





## 1. Loading data ----
### ... CRGs
hs_crgs <- readRDS(sprintf("%s/002_input_data/crgs_dec22.rds",path))
hs_crgs <- unique(hs_crgs$ENSEMBL)

### ... Expression data
normexpr_data_all <- 
  fread(sprintf("%s/001_preprocessed_data/%s/Expression/expr_normtpms_primary_%s.tsv",path,cancer_type,cancer_type)) %>%
  dplyr::rename("ENSEMBL" = "V1")

### ... Pathways data
genesets <- readRDS(sprintf("%s/002_input_data/datafiles/c2cp_set.rds",path))
crgs_paths <- readRDS(sprintf("%s/002_input_data/datafiles/crgs/crgs_paths.rds",path))



## 2. Preparing data ----
### ... Genes
all_genes <- unique(c(normexpr_data_all$ENSEMBL, hs_crgs))

### ... Path sets
kegg <- genesets %>% filter(str_detect(Set, "^KEGG_")) %>% filter(!str_detect(Set, "KEGG_MEDICUS"))
keggmed <- genesets %>% filter(str_detect(Set, "^KEGG_MEDICUS"))
reactome <- genesets %>% filter(str_detect(Set, "^REACTOME_"))
pid <- genesets %>% filter(str_detect(Set, "^PID_"))
biocarta <- genesets %>% filter(str_detect(Set, "^BIOCARTA_"))
wp <- genesets %>% filter(str_detect(Set, "^WP_"))

geneset_options <- list(
  KR = bind_rows(kegg, reactome),
  CP = genesets,
  crgs = crgs_paths,
  CPcrgs = bind_rows(genesets, crgs_paths),
  
  KEGG = kegg,
  KEGG_MED = keggmed,
  REACTOME = reactome,
  PID = pid,
  BIOCARTA = biocarta,
  WP = wp,
  
  KEGGcrgs = bind_rows(kegg, crgs_paths),
  KEGG_MEDcrgs = bind_rows(keggmed, crgs_paths),
  REACTOMEcrgs = bind_rows(reactome, crgs_paths),
  KRcrgs = bind_rows(kegg, reactome, crgs_paths),
  PIDcrgs = bind_rows(pid, crgs_paths),
  BIOCARTAcrgs = bind_rows(biocarta, crgs_paths),
  WPcrgs = bind_rows(wp, crgs_paths))

genesets <- geneset_options[[setpaths]]

if (is.null(genesets))
  stop("Unknown pathway option: ", setpaths)

message("Selected pathway mode: ", setpaths, " (",nrow(genesets)," pathways)")



## 3. Running PATHS ----
dslpaths <- foreach(i = seq_along(hs_crgs), .combine = rbind) %dopar% {
  dsl_PATHS(hs_crgs[i], genes2 = all_genes, geneset = genesets)
}





## 4. Saving data ----
saveRDS(dslpaths, sprintf("%s/paths_%s_%s.rds",fullpath,setpaths,cancer_type))



