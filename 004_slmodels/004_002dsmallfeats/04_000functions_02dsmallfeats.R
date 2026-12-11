## 0. INPUT ARGUMENTS --------------------------------------------------------------------------------------------------
parse_args <- function(args, defaults = list(), required = character()) {
  keys <- sub("^--", "", args[grepl("^--", args)])
  values <- args[match(paste0("--", keys), args) + 1]
  
  is_flag <- grepl("^--", values) | is.na(values)
  values[is_flag] <- TRUE
  
  params <- as.list(setNames(values, keys))
  
  # apply defaults
  for (name in names(defaults)) {
    if (!(name %in% names(params))) {
      params[[name]] <- defaults[[name]]
    }
  }
  
  # required check
  missing <- setdiff(required, names(params))
  if (length(missing) > 0) {
    stop(paste("Missing required arguments:", paste(missing, collapse = ", ")), call. = FALSE)
  }
  params
}

## 1. DSM SPLIT FUNCTIONS ----------------------------------------------------------------------------------------------
### ... DSM3 statistic function (safe merges)
compute_dsm3_stats <- function(genes_dt, labelled_pairs) {
  genes_dt <- genes_dt[,.(CV = CV[1], class_bin = class_bin[1]), by = Gene] # One class per gene
  
  gd <- unique(genes_dt[,.(Gene, CV)], by = "Gene") ## Keep Gene and CV
  setkey(gd, Gene)
  
  stats <- numeric(5)
  
  for (i in 1:5) {
    
    # Merge CRG
    dt <- merge(labelled_pairs, gd, by.x = "CRG", by.y = "Gene", all.x = TRUE, allow.cartesian = FALSE)
    setnames(dt, "CV", "CV_crg")
    
    # Merge Gene2
    dt <- merge(dt, gd, by.x = "Gene2", by.y = "Gene", all.x = TRUE, allow.cartesian = FALSE)
    setnames(dt, "CV", "CV_gene")
    
    ## Fraction of all labelled pairs that belong to DSM3 for that fold
    ## CRG and Gene have to be included in the same fold
    stats[i] <- mean(dt$CV_crg == i & dt$CV_gene == i) }
  
  return(stats) }

#### ... Fold-search optimization (maximize DSM3)
try_many_cvs <- function(labelled_pairs, genes_dt_base, K = 300) {
  
  best_score <- -Inf
  best_genes_dt <- NULL
  best_stats <- NULL
  
  for (k in 1:K) {
    genes_dt <- copy(genes_dt_base)
    
    ### Stratified fold assignment
    genes_dt[, CV := {
      n <- .N
      sample(rep(1:5, length.out = n)) }, by = class_bin]
    
    genes_dt <- genes_dt[,.(CV = CV[1], class_bin = class_bin[1]), by = Gene] # One class per gene
    
    stats <- compute_dsm3_stats(genes_dt, labelled_pairs) 
    score <- min(stats)
    
    if (score > best_score) {
      best_score <- score
      best_genes_dt <- copy(genes_dt)
      best_stats <- stats }
  }
  
  bestresults <- list(genes_dt = best_genes_dt,
                      dsm3_stats = best_stats,
                      best_score = best_score)
  
  return(bestresults) }


## 2. MERGE SCRIPT FUNCTIONS -------------------------------------------------------------------------------------------
### ... Read RDS, selecting the specified column names
readRDScols <- function(file = "/DEA/dsldea", cols = "all", path = fullpath, cancer = cancer_type){
  if (isTRUE(str_detect("all", cols))) {
    file <- readRDS(sprintf("%s/01_features_results/%s_%s%s.rds",path,file,includeSR,cancer))
    file <- file %>% mutate(ENSEMBLpair = paste(CRG, Gene2, sep = "_"))
  } else {
    file <- readRDS(sprintf("%s/01_features_results/%s_%s%s.rds",path,file,includeSR,cancer)) %>% dplyr::select(any_of(allcols))
    file <- file %>% mutate(ENSEMBLpair = paste(CRG, Gene2, sep = "_"))
  }
  file <- file[complete.cases(file[, 'Gene2']),]
  file <- setDT(file)
  return(file) }

### ... Read independent ARACNE COEXPR txt, selecting the specified column names
readARACNEtxts <- function(path = inputpath, cancer = cancer_type) {
  file <- fread(sprintf("%s/01_features_results/COEXPR/coexpr_network_%s.txt",path, cancer),
                select = c("Regulator", "Target", "pvalue"))
  
  file <- setnames(file, c("Regulator", "Target", "pvalue"), c("CRG", "Gene2", "correlexpr"))
  file <- mutate(file, ENSEMBLpair = paste(CRG, Gene2, sep = "_"),
                 correlexpr = ifelse(correlexpr == 0, 1, -log10(correlexpr)))
  
  return(file) }

### ... Read ATAC CVs results (04_003tunning)
readATAC <- function(case = "gi") {
  
  matchedIDs <- readRDS(sprintf("%s/002_input_data/datafiles/matchedIDs.rds",path))
  setDT(matchedIDs)
  
  atacseq_peaks <- readxl::read_xlsx(sprintf("%s/005_atacseq/inputdata/aav1898_data_s2.xlsx",path),
                                     skip = 22, na = "NA") %>% rename("Gene_Symbol" = "Gene Symbol")
  setDT(atacseq_peaks)
  
  atacseq_peaksIDs <- atacseq_peaks[,.(Peak_Name, Gene_Symbol)] %>% unique()
  
  file <- fread(sprintf("%s/aracne_outFolder_%s/network.txt",atacpath,case),
                select = c("Regulator", "Target", "pvalue"))
  
  file <- setnames(file, c("Regulator", "Target", "pvalue"), c("CRG", "Peak_Name", "ATACseq"))
  file <- file %>% mutate(ATACseq = ifelse(ATACseq == 0, 1, -log10(ATACseq)))
  
  file <- merge(file, atacseq_peaksIDs, by = "Peak_Name")
  file <- file[,.(CRG, Gene_Symbol, ATACseq)] %>% unique()
  
  file <- merge(file, matchedIDs, by.x = "Gene_Symbol", by.y = "Symbol")
  file <- file[,.(CRG, Gene, ATACseq)]
  file <- file[, .(max_value = max(ATACseq)), by = .(CRG, Gene)]
  
  file <- set_names(file, c("CRG","Gene2", paste0("log10_pval_ATACseq", toupper(case))))
  
  file <- file %>% mutate(ENSEMBLpair = paste(CRG, Gene2, sep = "_"))
  
  return(file) }

merge_feature_block <- function(acc, dt, meta_cols) {
  
  # Identify feature columns ONLY
  feature_cols <- setdiff(names(dt), meta_cols)
  
  # Keep ONLY keys + features
  dt <- dt[, c("CRG", "Gene2", "ENSEMBLpair", feature_cols), with = FALSE]
  
  setkey(dt, CRG, Gene2, ENSEMBLpair)
  
  merge(acc, dt, by = c("CRG", "Gene2", "ENSEMBLpair"), all.x = TRUE, sort  = FALSE)
}


## 3. UPDATE SCRIPT FUNCTIONS -------------------------------------------------------------------------------------------
### ... Replace or add new features to the DSMallfeats table
replace_feature_block <- function(acc, new_dt, idcols = c("CRG","Gene2","ENSEMBLpair")) {
  
  feat_cols <- setdiff(names(new_dt), idcols)
  existing <- intersect(feat_cols, names(acc))
  
  if (length(existing))
    acc[, (existing) := NULL]
  
  merge(acc, new_dt, by = idcols, all.x = TRUE, sort = FALSE)
}