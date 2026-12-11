# ----------------------------------------------------------------------------------------------------------------------
# Feature generation functions for synthetic lethality models
# Includes:
# - DiscoverSL-based features (DEA, MUTEX, COEXPR, PATHS)
# - Custom multi-omics features (wcoxt_DEA)
# - Utility functions for data preparation and MUTEX aggregation
# ----------------------------------------------------------------------------------------------------------------------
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

## 1. PREPARING DATA ---------------------------------------------------------------------------------------------------
### ... Returns sample IDs where a gene has a specific event (e.g. mutation = 1)
event_samples <- function(data, gene, evval = 1){
  gene_samples <- data %>% filter(ENSEMBL == gene) %>%
    tidyr::pivot_longer(cols = starts_with("TCGA"), names_to = "Sample", values_to = "event") %>%
    filter(event == evval) %>% dplyr::pull(Sample)
  
  return(gene_samples) }

### ... Extracts expression matrix for samples where a gene has a given event
event_expr <- function(data, gene, evval = 1, expr_data = rawexpr_data){
  gene_samples <- event_samples(data, gene, evval)
  gene_expr <- dplyr::select(expr_data, c(ENSEMBL, any_of(gene_samples)))
  
  return(gene_expr) }

### ... Merges event-specific expression matrices into a combined altered sample set
join_events <- function(case1, case2 = case1){
  joined_events <- full_join(case1, case2) %>% unique.data.frame() %>% tibble::column_to_rownames("ENSEMBL")
  
  return(joined_events) }

### ... Returns expression vector for a gene across all samples
expr_value <- function(data, gene){
  expr_val <- data %>% filter(ENSEMBL == gene) %>% tibble::column_to_rownames("ENSEMBL") %>%
    pivot_longer(cols = starts_with("TCGA")) %>% dplyr::pull(value)
  
  return(expr_val) }


## 2. DISCOVERSL ADAPTED FUNCTIONS -------------------------------------------------------------------------------------
### ... 2.1. DiscoverSL-based DEA: edgeR (mutation vs non-mutation groups) ----
### ... At least 3 mutated vs 3 non-mutated samples
dsl_DEA <- function (gene1, exprdata) {
  
  mutexpr <- event_samples(muts_data, gene1, evval = 1)
  mutexpr <- exprdata %>% select(all_of(mutexpr))
  
  if (ncol(mutexpr) >= 3) {
    nonmutexpr <- event_samples(muts_data, gene1, evval = 0)
    nonmutexpr <- exprdata %>% select(all_of(nonmutexpr))
    
    # rm(mutsamples)
    # gc()
    
    if (length(mutexpr) >= 3 && length(nonmutexpr) >= 3) {
      allexpr <- cbind(mutexpr, nonmutexpr)
      
      # allpotentialpairs <- paste(pmin(gene1, rownames(allexpr)), pmax(gene1, rownames(allexpr)), sep = "_")
      # allexpr <- allexpr[(allpotentialpairs %in% genepairs$ENSEMBLpair) == TRUE, ]
      
      group <- factor(c(rep("alt", ncol(mutexpr)), rep("nonalt", ncol(nonmutexpr))))
      
      ## ... DEA: edegeR exactTest
      y <- edgeR::DGEList(counts = allexpr, group = group)
      y <- edgeR::calcNormFactors(y)
      design <- model.matrix(~group)
      y <- edgeR::estimateDisp(y, design)
      de.tgw <- edgeR::exactTest(y)
      dt <- de.tgw$table
      
      ## ... OUTPUT
      dfgene <- data.frame(
        CRG = rep(gene1, length(rownames(dt))),
        Gene2 = rownames(dt),
        logFC_deaMut = dt$logFC,
        logCPM_deaMut = dt$logCPM,
        deaMut = dt$PValue,
        FDR_deaMut = p.adjust(dt$PValue, method = "fdr"),
        log10_pval_deaMut = -log10(dt$PValue),
        Nsamples_wt_deaMut = length(nonmutexpr),
        Nsamples_altered_deaMut = length(mutexpr)) %>%
        tibble::remove_rownames()
      gc()
      
      return(dfgene)
    }
  }   
  
  ## ... Not enough mut samples
  if (ncol(mutexpr) < 3) {
    dfgene <- data.frame(
      gene1, NA_character_, NA_integer_, NA_integer_, 1, -log10(1), NA_integer_, NA_integer_, length(mutexpr)) %>%
      setNames(c("CRG", "Gene2", "logFC_deaMut", "logCPM_deaMut", "deaMut", "log10_pval_deaMut", "FDR_deaMut",
                 "Nsamples_wt_deaMut", "Nsamples_altered_deaMut"))
    
    gc()
    return(dfgene)
  }
  
  ## ... Not enough NON-mut samples
  dfgene <- data.frame(
    gene1, NA_character_, NA_integer_, NA_integer_, 1, -log10(1), NA_integer_, length(nonmutexpr), length(mutexpr)) %>%
    setNames(c("CRG", "Gene2", "logFC_deaMut", "logCPM_deaMut", "deaMut", "log10_pval_deaMut", "FDR_deaMut",
               "Nsamples_wt_deaMut", "Nsamples_altered_deaMut"))
  
  gc()
  # setDT(dfgene)
  return(dfgene)
}

### ... 2.2. DiscoverSL-based MUTEX: hypergeometric test ----
### ... At least 3 mutated and 3 non-mutated samples
### ...   Input:  binary alteration matrix (genes x samples)
### ...   Output: data.table (CRG, Gene2, p-value, log10 p-value)

dsl_MUTEX <- function (gene1, genes2 = all_genes, eventdata = muts_data, evval = 1,
                       colname = c("mutexMut", "mutexGain", "mutexLoss")) {
  
  colname <- match.arg(colname)
  log10pval_colname <- paste("log10_pval_", colname, sep = "")
  mutmutex <- vector("list", length(genes2))
  
  gene1_mutsamples <- event_samples(eventdata, gene1, evval = evval)
  
  if (length(gene1_mutsamples) > 2) {
    for (j in 1:length(genes2)) {
      mutsamples <- event_samples(eventdata, genes2[j], evval = evval)
      
      if (length(mutsamples) > 2) {
        ## ... Both genes mutated
        gene1_gene2_mutsamples <- intersect(gene1_mutsamples, mutsamples)
        
        ## ... MUTEX: HYPERGEOMETRIC TEST
        mutmutex[[j]] <- data.frame(
          CRG = gene1,
          Gene2 = genes2[j],
          Mutex = (
            phyper(length(gene1_gene2_mutsamples) -1, # Both genes MUT
                   length(gene1_mutsamples), # Gene1 MUT
                   ncol(eventdata) - length(gene1_mutsamples), # Gene1 no mut
                   length(mutsamples), # Gene2 MUT
                   lower.tail = FALSE, log.p = FALSE)),
          log10Mutex = -log10(
            phyper(length(gene1_gene2_mutsamples) -1, # Both genes MUT
                   length(gene1_mutsamples), # Gene1 MUT
                   ncol(eventdata) - length(gene1_mutsamples), # Gene1 no mut
                   length(mutsamples), # Gene2 MUT
                   lower.tail = FALSE, log.p = FALSE))) %>%
          setNames(c("CRG", "Gene2", colname, log10pval_colname))
      }
      
      else {
        ## ... Not enough other gene mutated samples
        mutmutex[[j]] <- data.frame(gene1, genes2[j], 1, -log10(1)) %>%
          setNames(c("CRG", "Gene2", colname, log10pval_colname)) }
    }
  }
  
  if (length(gene1_mutsamples) <= 2) {
    ## ... Not enough Gene1 mutated samples
    mutmutex <- data.frame(gene1, NA_character_, 1, -log10(1)) %>%
      setNames(c("CRG", "Gene2", colname, log10pval_colname)) }
  
  mutmutex <- bind_rows(mutmutex)
  setDT(mutmutex)
  return(mutmutex)
}

### ... 2.3. DiscoverSL-based COEXPR: Pearson correlation (gene-gene, across samples) ----
### ... At least 4 mutated and 4 non-mutated samples
dsl_COEXPR <- function(gene1, genes2 = all_genes, exprdata){
  gene1_expr <- expr_value(exprdata, gene1)
  expcorr <- list()
  
  for (i in 1:length(genes2)) {
    genes_expr <- expr_value(exprdata, genes2[i])
    
    ## ... Correlation matrix
    if (length(gene1_expr) >= 4 && length(genes_expr) >= 4) {
      cv <- cor(gene1_expr, genes_expr, method = "pearson")
      
      if (!is.na(cv)) {
        ## ... TEST CORRELATION
        expcorr[[i]] <- data.frame(CRG = gene1,
                                   Gene2 = genes2[i],
                                   # exp.correlation = as.numeric(cor.test(gene1_expr, genes_expr,method = "pearson")$estimate),
                                   correlexpr = cor.test(gene1_expr, genes_expr, method = "pearson")$p.value,
                                   log10_pval_correlexpr = -log10(cor.test(gene1_expr, genes_expr, method = "pearson")$p.value))
      }
    }
    ## No CORREL
    else {
      expcorr[[i]] <- data.frame(CRG = gene1,
                                 Gene2 = genes2[i],
                                 # exp.correlation = NA_integer_,
                                 correlexpr = 1,
                                 log10_pval_correlexpr = -log10(1)) }
  }
  cordata <- bind_rows(expcorr)
  setDT(cordata)
  return(cordata)
}

### ... 2.4. DiscoverSL-based PATHS: hypergeometric test ----
### In R:  phyper(k - 1, K, N - K, n, lower.tail = FALSE)
###
### Pathway-level co-membership enrichment between gene pairs:
###   - N = total number of pathways
###
### For each (CRG, Gene2) pair:
###   - Counts the number of pathways containing CRG (gene1) = K
###   - Counts the number of pathways containing Gene2 = n
###   - Counts the number of pathways containing both genes = k
###   - Applies a single hypergeometric test across ALL pathways


### Note:
### This feature captures co-membership (same pathway), while complementary
### features (e.g. MUTEX) capture alternative pathway relationships.



dsl_PATHS <- function(gene1, genes2 = all_genes, geneset = genesets){
  pathpval <- numeric(length(genes2))
  n_path_both <- numeric(length(genes2))
  n_path_crg <- numeric(length(genes2))
  n_path_gene2 <- numeric(length(genes2))
  # print(paths)
  
  for (i in seq_along(genes2)) {
    n_path_both[i] <- 0
    n_path_crg[i] <- 0
    n_path_gene2[i] <- 0
    
    for (j in seq_len(nrow(geneset))) {
      ### ... Gene list for each pathway
      genes <- unlist(strsplit(geneset[j, 2], ","))
      
      if (gene1 %in% genes){
        ### ... CRG in gene list = K
        n_path_crg[i] = n_path_crg[i] + 1 }
      
      if (genes2[i] %in% genes){
        ### ... Gene2 in gene list = n
        n_path_gene2[i] = n_path_gene2[i] + 1 }
      
      if (gene1 %in% genes && genes2[i] %in% genes) {
        ### ... Both genes in gene list: k
        n_path_both[i] = n_path_both[i] + 1 }
      # print(j)
    }
    
    ### ... PATHS: HYPERGEOMETRIC TEST (after iterating over all pathways)
    ### One aggregated score per gene pair, interpretable measure of pathway co-localization.
    allc <- nrow(geneset) # = N (no genesets)
    n_paths_nocrg <- allc - n_path_crg[i]
    pathpval[i] <- phyper((n_path_both[i] - 1), n_path_crg[i], n_paths_nocrg, n_path_gene2[i],
                          lower.tail = FALSE, log.p = FALSE) }
  
  # genepath <- data.frame(CRG = rep(gene1, length(genes2)),
  #                        Gene2 = genes2,
  #                        paths = pathpval,
  #                        log10_pval_paths = -log10(pathpval))
  genepath <- data.frame(CRG = rep(gene1, length(genes2)),
                         Gene2 = genes2,
                         Ncrg_only = n_path_crg - n_path_both,
                         Ngene2_only = n_path_gene2 - n_path_both,
                         Nboth = n_path_both,
                         Nneither = nrow(geneset) - n_path_crg - n_path_gene2 + n_path_both,
                         paths = pathpval,
                         log10_pval_paths = -log10(pathpval))
  
  names(genepath)[names(genepath) == "paths"] <- paste0("paths", setpaths)
  names(genepath)[names(genepath) == "log10_pval_paths"] <- paste0("log10_pval_paths", setpaths)
  
  # setDT(genepath)
  return(genepath)
}


## 3. NOVEL FEATURES ---------------------------------------------------------------------------------------------------
### ... Custom DEA: Wilcoxon test across combined multi-omics events
wcoxt_DEA <- function (gene1, mutdsl = "no", exprdata, # muts_data, met_data, loss_data, gain_data,
                       event1 = c("muts", "met", "loss", "gain", "muts_loss", "muts_met", "loss_met", "muts_met_loss")) {
  
  event1 <- match.arg(event1)
  events <- str_split(event1, "_", simplify = TRUE)
  
  allevents <- c("Mut", "Met", "Loss", "Gain")
  names(allevents) <- c("muts", "met", "loss", "gain")
  
  deaname <- paste0("dea", paste0(allevents[events], collapse = ""))
  deacolnames <- c("CRG", "Gene2", paste0("logFC_", deaname), deaname, paste0("FDR_", deaname), 
                   paste0("log10_pval_", deaname), paste0("NSamples_wt_", deaname), paste0("NSamples_alt_", deaname))
  
  ## Input data
  mutsexpr <- event_expr(muts_data, gene1, evval = 1, expr_data = exprdata)
  metexpr <- event_expr(met_data, gene1, evval = 1, expr_data = exprdata)
  lossexpr <- event_expr(loss_data, gene1, evval = 1, expr_data = exprdata)
  gainexpr <- event_expr(gain_data, gene1, evval = 1, expr_data = exprdata)
  
  ## Preparing data
  ### ... Unique events
  if ("muts" %in% events && length(events) == 1) {
    altexpr <- join_events(mutsexpr)}
  
  if ("met" %in% events && length(events) == 1) {
    altexpr <- join_events(metexpr)}
  
  if ("loss" %in% events && length(events) == 1) {
    altexpr <- join_events(lossexpr)}
  
  if ("gain" %in% events && length(events) == 1) {
    altexpr <- join_events(gainexpr)
  }
  
  ### ... Two events
  if ("muts" %in% events && "met" %in% events && length(events) == 2) {
    altexpr <- join_events(mutsexpr, metexpr)}
  
  if ("muts" %in% events && "loss" %in% events && length(events) == 2) {
    altexpr <- join_events(mutsexpr, lossexpr)}
  
  if ("loss" %in% events && "met" %in% events && length(events) == 2) {
    altexpr <- join_events(lossexpr, metexpr)}
  
  ### ... All events
  if ("muts" %in% events && "met" %in% events && "loss" %in% events) {
    altexpr <- full_join(mutsexpr, lossexpr) %>% join_events(metexpr)}
  
  ## DEA
  if (length(altexpr) >= 8) {
    nonmut_samples <- event_samples(muts_data, gene1, evval = 0)
    nonmet_samples <- event_samples(met_data, gene1, evval = 0)
    nonloss_samples <- event_samples(loss_data, gene1, evval = 0)
    
    wtexpr <- dplyr::select(exprdata, any_of(Reduce(intersect,list(nonmut_samples, nonloss_samples, nonmet_samples))))
    
    if("muts" %in% events && length(events) == 1 && mutdsl == "dsl") {
      wtexpr <- dplyr::select(exprdata, any_of(Reduce(intersect, list(nonmut_samples))))}
    
    if("gain" %in% events && length(events) == 1) {
      nongains_samples <- event_samples(gain_data, gene1, evval = 0)
      wtexpr <- dplyr::select(exprdata, any_of(Reduce(intersect, list(nongains_samples)))) }
    
    if (exists("wtexpr") && length(wtexpr) >= 8) {
      
      allexpr <- cbind(altexpr, wtexpr)
      
      # allpotentialpairs <- paste(pmin(gene1, rownames(allexpr)), pmax(gene1, rownames(allexpr)), sep = "_")
      # allexpr <- allexpr[(allpotentialpairs %in% genepairs$ENSEMBLpair) == TRUE, ]
      
      group <- factor(c(rep("alt", ncol(altexpr)), rep("nonalt", ncol(wtexpr))))
      
      ## Normalize data by group
      y <- edgeR::DGEList(counts = allexpr, group = group)
      ## Remove rows consistently have zero or very low counts
      keep <- edgeR::filterByExpr(y)
      ## Perform TMM normalization and transfer to CPM (Counts Per Million)
      y <- edgeR::calcNormFactors(y[keep, keep.lib.sizes = FALSE])
      
      count_norm <- edgeR::cpm(y) %>% as.data.frame()
      
      ### ... WILCOXON-DEA
      pvalues <- sapply(1:nrow(count_norm), function(i){
        data <- cbind.data.frame(
          gene = count_norm[i,] %>% t() %>% as.numeric(), group)
        
        p <- wilcox.test(gene ~ group, data)$p.value
        return(p)})
      
      ## OUTPUT table
      dfgene <- data.frame(
        CRG = rep(gene1, length(rownames(count_norm))),
        Gene2 = rownames(count_norm),
        logFC = log2(rowMeans(select(count_norm, all_of(colnames(altexpr))))/
                       rowMeans(select(count_norm, all_of(colnames(wtexpr))))),
        dea = pvalues,
        FDR = p.adjust(pvalues, method = "fdr"),
        log10_pval = -log10(pvalues),
        Nsamples_wt = length(wtexpr),
        Nsamples_altered = length(altexpr)) %>%
        tibble::remove_rownames() %>%
        setNames(deacolnames) # %>% as.matrix()
      
    }
    
    if ((exists("wtexpr") && length(wtexpr) < 8) ||
        (exists("nonaltexpr") && length(nonaltexpr) < 8) ||
        (exists("wtexpr") == FALSE && exists("nonaltexpr") == FALSE)) {
      
      ## NO DEA
      dfgene <- data.frame(gene1, NA_character_, NA_integer_, 1, NA_integer_, -log10(1), NA_integer_, length(altexpr)) %>%
        setNames(deacolnames) # %>% as.matrix()
    }
  }
  
  if (length(altexpr) < 8) { 
    ## NO DEA
    dfgene <- data.frame(gene1, NA_character_, NA_integer_, 1, NA_integer_, -log10(1), NA_integer_, length(altexpr)) %>%
      setNames(deacolnames) # %>% as.matrix()
  }
  
  setDT(dfgene)
  return(dfgene)
  #}
}


### ... Read MUTEX results: loads and aggregates selected MUTEX features from parquet chunks
### ...   Input:  combination_dt (selected MUTEX comparisons)
### ...   Output: merged feature table (CRG, Gene2, selected comparisons)

read_mutex_group <- function(combination_dt) {
  if (nrow(combination_dt) == 0) {
    return(data.table())
  }
  
  paths <- unique(combination_dt$path)
  
  out <- lapply(paths, function(file_name) {
    
    message("Processing: ", file_name)
    
    combinations <- combination_dt[path == file_name, Comparison]
    
    folder <- file.path(mutexpath, "mutex_chunks", paste0("mutex_pvals_", file_name, "_", cancer_type))
    files <- list.files(folder)
    if (length(files) == 0) stop("No files found in ", folder)
    
    dt_list <- lapply(files, function(chunk) {
      
      dt <- read_parquet(file.path(folder, chunk, "part-0.parquet"))
      dt <- as.data.table(dt)
      
      
      cols <- intersect(c("CRG", "Gene", combinations), names(dt))
      dt[, ..cols]
    })
    
    rbindlist(dt_list, use.names = TRUE)
  })
  
  result <- Reduce(function(x, y) merge(x, y, by = c("CRG", "Gene"), all = TRUE), out)
  result <- setDT(result)
  
  # log transform
  result[, paste0("log10_pval_",
                  combination_dt$Comparison) := -log10(pmax(.SD, 1e-300)),
         .SDcols = combination_dt$Comparison]
  
  if ("Gene" %in% names(result)) {
    setnames(result, "Gene", "Gene2")
  }
  
  return(result)
}
