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

## 1. OOB error --------------------------------------------------------------------------------------------------------
### ... Compute OOB error for a single DSM fold and a single number of trees
ranger_oob_dsm <- function(df, feature_cols, dsm_col, ntrees,
                           seed = 123, class_weights = c("0" = 1, "1" = 5)) {
  
  train_df <- df[get(dsm_col) == "train"]
  
  feature_cols <- intersect(feature_cols, names(df))
  if (length(feature_cols) == 0) {
    warning("No valid features")
    return(NA)
  }
  
  # Keep features + target
  train_df <- train_df[, c(feature_cols, "myclass"), with = FALSE]
  train_df <- na.omit(train_df)

  # Check class diversity
  if (length(unique(train_df$myclass)) < 2) {
    warning("Only one class present")
    return(NA)
  }
  
  # Target as factor
  train_df[, myclass := factor(myclass, levels = c(0, 1))]
  
  # Train ranger model with OOB
  rf <- ranger(dependent.variable.name = "myclass",
               data = train_df,
               classification = TRUE,
               num.trees = ntrees,
               importance = "impurity",
               class.weights = class_weights,
               seed = seed,
               num.threads = 1,
               write.forest = FALSE)
  
  # Return OOB error
  prederror <- rf$prediction.error
  return(prederror)
}

### ... Compute OOB error curves for all 5 DSM folds and a vector of tree counts
compute_oob_curves <- function(df, feature_cols, dsm_cols, ntrees_vec = c(50, 100, 150, 200, 300), seed0 = 1000,
                               class_weights = c("0" = 1, "1" = 5)) {
  

  oob_mat <- foreach(
    i = seq_along(dsm_cols), .combine  = rbind, .packages = c("data.table", "ranger"), .export = "ranger_oob_dsm") %dopar% {
      fold_seed <- seed0 + i
      
      sapply(ntrees_vec, function(nt) { 
        ranger_oob_dsm(df = df, feature_cols = feature_cols, dsm_col = dsm_cols[i],
                       ntrees = nt, seed = fold_seed, class_weights = class_weights)
      })
      }
  
  colnames(oob_mat) <- paste0("trees_", ntrees_vec)
  rownames(oob_mat) <- dsm_cols
  
  oob_mat
}

### ... Run OOB for the defined groups
run_oob_for_family <- function(family_name, family_features, df, dsm_cols, ntrees_vec, seed0, class_weights) {
  
  message("Running OOB for family: ", family_name)
  
  oob_mat <- compute_oob_curves(df = df, feature_cols  = family_features, dsm_cols = dsm_cols,
                                ntrees_vec = ntrees_vec, seed0 = seed0, class_weights = class_weights)
  return(oob_mat)
}

### ... Plot
plot_oob_family <- function(data, family, ncol = 5, cv_colors) {
  
  ggplot(data %>% filter(family_group == family), aes(x = nt, y = oob_error, color = cv)) +
    geom_line() +
    geom_vline(xintercept = 300, linetype = "dashed") +
    facet_wrap(~ model, ncol = ncol) +
    scale_color_manual(values = cv_colors, drop = FALSE) +
    theme_classic() +
    labs(title = paste0("OOB curves - ", family),
         x = "Number of trees", y = "OOB error", color = "CV")
}


## 2. Correlation feature selection ------------------------------------------------------------------------------------
### ... Build features paths
build_feature_path <- function(base_path, cancer_type, method) {
  
  fullpath <- file.path(base_path, "004_slmodels", cancer_type, "03_featselection", method)
  
  dir.create(fullpath, recursive = TRUE, showWarnings = FALSE)
  return(fullpath)
}

build_feature_family_map <- function(feature_families) {
  
  data.table(feature = unlist(feature_families),
             family = rep(names(feature_families), times = lengths(feature_families)))
  }

### ... Compute complexity per family
compute_dea_complexity <- function(feature) {
  
  f <- gsub("^dea", "", feature) # remove "dea" prefix
  
  ## Count number of omics keywords
  score <- 0
  
  if (grepl("Mut", f)) score <- score + 1
  if (grepl("Loss", f)) score <- score + 1
  if (grepl("Met", f)) score <- score + 1
  if (grepl("Gain", f)) score <- score + 1
  
  score
}

compute_path_complexity <- function(feature) {

  path_ranks <- c(
    paths_crgs = 1,
    
    ### ... Small collections: 15-300
    paths_KEGG = 2,
    paths_PID = 2,
    paths_BIOCARTA = 2,
    
    ### ... Small + CRGs
    paths_KEGGcrgs = 3,
    paths_PIDcrgs = 3,
    paths_BIOCARTAcrgs = 3,
    
    ### ... Medium collections: 600-2000
    paths_WP = 4,
    paths_KEGG_MED = 4,
    paths_REACTOME = 4,
    dSL_paths_KR = 4,
    
    ### ... Medium + CRGs
    paths_WPcrgs = 5,
    paths_KEGG_MEDcrgs = 5,
    paths_KRcrgs = 5,
    paths_REACTOMEcrgs = 5,

    ### ... Large collections: 3000
    paths_CP = 6,
    paths_CPcrgs = 7)
  
  if (feature %in% names(path_ranks))
    return(path_ranks[[feature]])
  
  Inf
}

compute_atac_complexity <- function(feature) {
  if (feature == "ATACseqPANCAN") return(2)
  if (feature == "ATACseqGI") return(1)
  
  Inf
}

compute_mutex_complexity <- function(feature, mutex_metadata) {
  row <- mutex_metadata[Comparison == feature]
  if (nrow(row) == 0) return(Inf)
  row$Var1_omics + row$Var2_omics
}

### ... Compute global complexity
compute_feature_complexity <- function(feature, mutex_metadata) {
  ## MUTEX
  if (feature %in% mutex_metadata$Comparison) {
    return(compute_mutex_complexity(feature, mutex_metadata))
  }
  
  ## DEA
  if (grepl("^dea", feature)) {
    return(compute_dea_complexity(feature))
  }
  
  ## ATAC
  if (grepl("^ATAC", feature)) {
    return(compute_atac_complexity(feature))
  }
  
  ## PATH
  if (grepl("^paths_", feature) || grepl("^dSL_paths_", feature)) {
    return(compute_path_complexity(feature))
  }
  
  ## COEXPR
  if (feature == "correlexpr") {
    return(1)
  }
  
  ## fallback
  return(nchar(feature))
}



# compute_path_complexity <- function(feature) {
#   
#   if (grepl("crgs", feature) & !grepl("CP", feature)) return(1)
#   if (grepl("dSL", feature)) return(2)
#   if (grepl("CP$", feature)) return(3)
#   if (grepl("CPcrgs", feature)) return(4)
#   
#   Inf
# }