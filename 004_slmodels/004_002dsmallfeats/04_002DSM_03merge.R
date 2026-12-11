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
          "correlexpr",
          "pathsKR", "pathsCP", "pathscrgs", "pathsCPcrgs", "pathsKRcrgs",
          "pathsKEGG", "pathsKEGG_MED", "pathsREACTOME", "pathsPID", "pathsBIOCARTA", "pathsWP",
          "pathsKEGGcrgs", "pathsKEGG_MEDcrgs", "pathsREACTOMEcrgs", "pathsPIDcrgs",
          "pathsBIOCARTAcrgs", "pathsWPcrgs",
          "ATACseqGI", "ATACseqPANCAN")





## 1. Loading data ----
### ... MUTEX combinations and labelled pairs
mutexcombinations <- readRDS(file.path(path, "004_slmodels", "datafiles", "mutex_combinations.rds")) %>% setDT()
dsmsplits <- readRDS(file.path(fullpath, paste0("DSMsplits_", includeSR, cancer_type, ".rds")))

### ... Define columns of interest ---
mutexcols <- c(paste0("log10_pval_", mutexcombinations$Comparison))
log10_cols <- c(sprintf("log10_pval_%s", cols), mutexcols)
allcols <- c("CRG", "Gene2", log10_cols)
featcols <- str_replace(allcols,"^log10_pval_","")[-c(1:2)]
# setnames(dsmsplits, "Gene2", "Gene", skip_absent = TRUE)



## 2. Preparing data ----
### ... 2.1. Load DSM-aware MUTEX paths ----
mutexpath <- file.path(path, "tmp_mutex_paths")
mutex_files <- list.files(mutexpath,
                          pattern = paste0("^mutex_path_.*_", cancer_type, "\\.rds$"),
                          full.names = TRUE)

stopifnot(length(mutex_files) > 0)

message("Found ", length(mutex_files), " MUTEX path files.")

### ... 2.2. Load the first file to initialize accumulator ----
acc <- readRDS(mutex_files[1]) %>% as.data.table()
setkey(acc, CRG, Gene2, ENSEMBLpair)



## 3. Running ----
### ... 3.1. Sequentially merge remaining MUTEX paths ----
for (f in mutex_files[-1]) {
  message("Merging MUTEX path file: ", basename(f))
  dt <- readRDS(f) %>%  as.data.table()
  
  # Only bring in NEW feature columns
  new_cols <- setdiff(names(dt), names(acc))
  
  if (!length(new_cols)) next
  
  acc <- merge(acc, dt[, c("CRG", "Gene2", "ENSEMBLpair", new_cols), with = FALSE],
               by = c("CRG", "Gene2", "ENSEMBLpair"), all.x = TRUE, sort = FALSE)
}

message("All MUTEX paths merged.")

# Safety check
stopifnot(all(meta_cols %in% names(acc)))

### ... 3.2. Add dSL data ----
message("Processing dSL")

dsldea <- readRDScols("/DEA/dsldea", cols = allcols, path = inputpath) %>%
  rename_all(~str_replace(.,"^log10_pval_","")) %>% rename_with(~paste0("dSL_", .x), .cols = any_of(cols))
dslmutex  <- readRDScols("/MUTEX/dslmutex", cols = allcols, path = inputpath) %>%
  rename_all(~str_replace(.,"^log10_pval_","")) %>% rename_with(~paste0("dSL_", .x), .cols = any_of(cols))
dslcoexpr <- readRDScols("/COEXPR/dslcoexpr", cols = allcols, path = inputpath) %>%
  rename_all(~str_replace(.,"^log10_pval_","")) %>% rename_with(~paste0("dSL_", .x), .cols = any_of(cols))
dslpaths  <- readRDScols("/PATHS/paths_KR", cols = allcols, path = inputpath) %>%
  rename_all(~str_replace(.,"^log10_pval_","")) %>% rename_with(~paste0("dSL_", .x), .cols = any_of(cols))


acc <- merge_feature_block(acc, dsldea, meta_cols)
acc <- merge_feature_block(acc, dslmutex, meta_cols)
acc <- merge_feature_block(acc, dslcoexpr, meta_cols)
acc <- merge_feature_block(acc, dslpaths, meta_cols)
stopifnot(!any(duplicated(acc[, .(CRG, Gene2, ENSEMBLpair)])))

### ... 3.3. Add DEA data ----
message("Processing DEA")

dea_blocks <- c("mlrdea_gain","mlrdea_loss","mlrdea_loss_met","mlrdea_met",
                "mlrdea_muts","mlrdea_muts_loss","mlrdea_muts_met","mlrdea_muts_met_loss")

for (b in dea_blocks) {
  dt <- readRDScols(paste0("/DEA/", b), cols = allcols, path = inputpath) %>%
    rename_all(~str_replace(.,"^log10_pval_",""))
  acc <- merge_feature_block(acc, dt, meta_cols)
}

stopifnot(!any(duplicated(acc[, .(CRG, Gene2, ENSEMBLpair)])))

### ... 3.4. Add COEXPR data ----
message("Processing COEXPR")

coexpr <- readARACNEtxts(path = inputpath)
acc <- merge_feature_block(acc, coexpr, meta_cols)
stopifnot(!any(duplicated(acc[, .(CRG, Gene2, ENSEMBLpair)])))

### ... 3.5. Add PATHS data ----
message("Processing PATHS")

paths_blocks <- c("paths_CP", "paths_crgs", "paths_CPcrgs", "paths_KRcrgs",
                  "paths_KEGG", "paths_KEGG_MED", "paths_REACTOME", "paths_PID", "paths_BIOCARTA", "paths_WP",
                  "paths_KEGGcrgs", "paths_KEGG_MEDcrgs", "paths_REACTOMEcrgs", "paths_PIDcrgs",
                  "paths_BIOCARTAcrgs", "paths_WPcrgs")

for (p in paths_blocks) {
  dt <- readRDScols(paste0("/PATHS/", p), cols = allcols, path = inputpath)  %>%
    rename_all(~str_replace(.,"^log10_pval_",""))
  acc <- merge_feature_block(acc, dt, meta_cols)
}
stopifnot(!any(duplicated(acc[, .(CRG, Gene2, ENSEMBLpair)])))

### ... 3.6. Add ATAC data ----
message("Processing ATAC")

atac_gi <- readATAC(case = "gi") %>% rename_all(~str_replace(.,"^log10_pval_",""))
atac_pancan <- readATAC(case = "pancan") %>% rename_all(~str_replace(.,"^log10_pval_",""))

acc <- merge_feature_block(acc, atac_gi, meta_cols)
acc <- merge_feature_block(acc, atac_pancan, meta_cols)
stopifnot(!any(duplicated(acc[, .(CRG, Gene2, ENSEMBLpair)])))



## 4. Combining all data ----
message("Combining ALL")

### ... 4.1. NA handling ----
### ... Replace NA by 0 (for FEATURES ONLY)
feature_cols <- setdiff(names(acc), meta_cols)

acc[, (feature_cols) := lapply(.SD, function(x) fifelse(is.na(x), 0, x)), .SDcols = feature_cols]



## 5. Sanity checks ----
bad_cols <- names(acc)[grepl("\\.x$|\\.y$", names(acc))]
bad_cols

stopifnot(!any(duplicated(acc[, .(CRG, Gene2, ENSEMBLpair)])))
stopifnot(!any(grepl("\\.x$|\\.y$", names(acc))))

message("Final feature table is consistent.")

setcolorder(acc,  c(meta_cols, feature_cols))





## 6. Saving data ----
message("Saving data")
saveRDS(acc, sprintf("%s/DSMallfeats_%s%s.rds",fullpath,includeSR,cancer_type))

message("Final feature table written ")


# dslpaths  <- readRDScols("/PATHS/pathsdSL", cols = allcols, path = inputpath) %>%
#   rename_all(~str_replace(.,"^log10_pval_","")) %>% rename_with(~paste0("dSL_", .x), .cols = any_of(cols))
# paths_blocks <- c("pathsCP","pathsCPcrgs","pathscrgs")
# "pathsdSL", "pathsCP", "pathscrgs", "pathsCPcrgs",
