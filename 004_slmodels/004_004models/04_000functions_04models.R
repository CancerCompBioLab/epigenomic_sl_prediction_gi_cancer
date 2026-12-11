## 0. INPUT ARGUMENTS --------------------------------------------------------------------------------------------------
parse_args <- function(args, defaults = list(), required = character()) {
  keys <- sub("^--", "", args[grepl("^--", args)])
  values <- args[match(paste0("--", keys), args) + 1]
  values <- as.character(values)
  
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

## 1. Input and paths --------------------------------------------------------------------------------------------------
clean_cv_names <- function(x) {
  names(x) <- sub("^[^_]+_", "", names(x))
  x
  }

build_model_path <- function(base_path, cancer_type, approach, feature_model = NULL, weight_flag = "notW",
                             dsm = NULL, learner = NULL, run_id = NULL) {
  # approach,     # "base", "corr"
  # model,        # "RF", "XGB"
  # dsm,          # "DSM1", "DSM2", "DSM3"
  # weight_flag,  # "W", "notW"  
  parts <- c(base_path, "004_slmodels", cancer_type, "04_models", approach, feature_model, weight_flag,
             dsm, learner, run_id)
  
  parts <- parts[!is.null(parts) & parts != ""]
  
  fullpath <- do.call(file.path, as.list(parts))
  
  ## Create main directory
  dir.create(fullpath, recursive = TRUE, showWarnings = FALSE)
  
  ## Create standard subfolders ONLY for full runs (when run_id exists)
  if (!is.null(run_id)) {
    subdirs <- c("model", "evaluation", "importance", "metadata", "plots")
    
    for (sd in subdirs) {
      dir.create(file.path(fullpath, sd), recursive = TRUE, showWarnings = FALSE)
    }
  }
  
  return(fullpath)
}

## 2. Data preparation -------------------------------------------------------------------------------------------------
combine <- function(...) unique(unlist(list(...), use.names = FALSE))

get_dsm_splitids <- function(task, dsm_mode) {
  s <- task$data(cols = "split_dsm")$split_dsm
  
  list(train = which(s == "train"), 
       test = which(s == dsm_mode))
  }

## 3. Modeling and training --------------------------------------------------------------------------------------------
# nthreads <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", 8))

build_dsm_tasks <- function(df, selected_features, dsm_cols, dsm_mode) {
  
  is_list <- is.list(selected_features)
  
  tasks <- vector("list", length(dsm_cols))
  names(tasks) <- dsm_cols
  
  for (i in seq_along(dsm_cols)) {
    
    dsm_col <- dsm_cols[i]
    
    dt <- copy(df)
    
    dt[, split_dsm := as.character(get(dsm_col))]
    dt <- dt[split_dsm %in% c("train", dsm_mode)]
    
    dt[, myclass := factor(myclass, levels = c(0, 1))]
    
    # Handle global OR per-fold features
    selected_features_i <- if (is_list) selected_features[[i]] else selected_features
    
    if (length(selected_features_i) == 0) {
      stop("No features provided to build_dsm_tasks()")
      }
    
    # Check missing features per fold
    missing_cols <- setdiff(selected_features_i, colnames(df))
    if (length(missing_cols) > 0) {
      stop("Missing features in dataset: ", paste(missing_cols, collapse = ", "))
    }
    
    keep_cols <- c(selected_features_i, "myclass", "split_dsm")
    dt <- dt[, ..keep_cols]
    
    task <- TaskClassif$new(id = dsm_col, backend = dt, target = "myclass", positive = "1")
    
    task$col_roles$feature <- setdiff(task$col_roles$feature, "split_dsm")
    
    tasks[[i]] <- task
  }
  
  return(tasks)
}

build_autotuners <- function(learner_id, nfolds, measure, use_weights = FALSE, class_weights = NULL, seed0 = 1000) {
  
  if (!learner_id %in% c("RF","XGB","EN")) {
    stop("Unsupported algorithm ID: ", learner_id)
  }
  
  lapply(seq_len(nfolds), function(i) {
    
    set.seed(seed0 + i)
    
    learner <- switch(
      learner_id,
      
      ## Random Forest
      RF = lrn("classif.ranger", predict_type = "prob", importance = "impurity", num.trees = 300, num.threads = 8, # 8
               # seed = seed0 + i,
               mtry.ratio = to_tune(0.2, 0.8),
               min.node.size = to_tune(p_int(1, 10)),
               sample.fraction = to_tune(0.5, 1.0),
               replace = TRUE),
      
      ## XGBoost
      XGB = lrn("classif.xgboost", predict_type = "prob", booster = "gbtree", nthread = 8,
                nrounds = to_tune(100, 400),
                eta = to_tune(0.03, 0.3, logscale = TRUE),
                max_depth = to_tune(3, 6),
                min_child_weight = to_tune(1, 10),
                subsample = to_tune(0.6, 1.0),
                colsample_bytree = to_tune(0.6, 1.0)),
      
      ## Elastic Net
      EN = lrn("classif.glmnet", predict_type = "prob",
               alpha = to_tune(0.5, 1.0))
      )
    
    ## Add weights ONLY if requested (clean separation)
    if (use_weights && learner_id == "RF" && !is.null(class_weights)) {
      learner$param_set$values$class.weights <- class_weights
    }
    
    auto_tuner(learner = learner,
               tuner = tnr("random_search", batch_size = 10),
               resampling = rsmp("cv", folds = 5),
               measure = measure,
               term_evals = 15)
    })
}

get_tunable_learner <- function(learner_id) {
  switch(learner_id,
         
         RF = lrn("classif.ranger", predict_type = "prob", importance = "impurity", num.trees = 300, num.threads = 8,
                  mtry.ratio = to_tune(0.2, 0.8),
                  min.node.size = to_tune(p_int(1, 10)),
                  sample.fraction = to_tune(0.5, 1.0),
                  replace = TRUE),
         
         XGB = lrn("classif.xgboost", predict_type = "prob", booster = "gbtree", nthread = 8,
                   nrounds = to_tune(100, 400),
                   eta = to_tune(0.03, 0.3, logscale = TRUE),
                   max_depth = to_tune(3, 6),
                   min_child_weight = to_tune(1, 10),
                   subsample = to_tune(0.6, 1.0),
                   colsample_bytree = to_tune(0.6, 1.0)),
         
         EN = lrn("classif.glmnet", predict_type = "prob",
                  alpha = to_tune(0.5, 1.0)))
  }

train_dsm_models <- function(tasks, autotuners, dsm_mode) {
  
  stopifnot(length(tasks) == length(autotuners))
  
  tuned_models <- vector("list", length(tasks))
  preds_train <- vector("list", length(tasks))
  preds_test <- vector("list", length(tasks))
  
  names(tuned_models) <- names(tasks)
  names(preds_train) <- names(tasks)
  names(preds_test) <- names(tasks)
  
  for (i in seq_along(tasks)) {
    
    task <- tasks[[i]]
    ids <- get_dsm_splitids(task, dsm_mode)
    
    tuned_models[[i]] <- autotuners[[i]]$train(task, row_ids = ids$train)
    preds_train[[i]] <- tuned_models[[i]]$predict(task, row_ids = ids$train)
    preds_test[[i]] <- tuned_models[[i]]$predict_newdata(
      as.data.frame(task$data(rows = ids$test)))
  }
  
  list(tuned_models = tuned_models,
       preds_train = preds_train,
       preds_test = preds_test)
}

## 4. Evaluation and metrics -------------------------------------------------------------------------------------------
pred_to_table <- function(pred) {
  df <- as.data.table(pred)
  df[, truth := factor(truth, levels = c("0","1"))]
  df[, response := factor(response, levels = c("0","1"))]
  df
}

### ... Compute scores and curves
compute_cv_scores <- function(pred_list, measures, msr_names) {
  
  rbindlist(lapply(seq_along(pred_list), function(i) {
    
    scores <- sapply(measures, function(m) {
      val <- pred_list[[i]]$score(m)
      
      # FORCE SCALAR OUTPUT
      if (length(val) > 1) {
        mean(val, na.rm = TRUE)
      } else {
        val
      }
    })
    
    # names(scores) <- vapply(measures, function(m) m$id, character(1))
    names(scores) <- msr_names
    
    data.table(CV = names(pred_list)[i], Metric = names(scores), Value = as.numeric(scores))
  }))
}

compute_f1_curve <- function(pred, thresholds) {
  df <- pred_to_table(pred)
  truth <- as.numeric(as.character(df$truth))
  probs <- df$prob.1
  
  rbindlist(lapply(thresholds, function(t) {
    pred_label <- probs >= t
    # TP <- sum(pred_label & truth)
    # FP <- sum(pred_label & !truth)
    # FN <- sum(!pred_label & truth)
    TP <- sum(pred_label & truth == 1)
    FP <- sum(pred_label & truth == 0)
    FN <- sum(!pred_label & truth == 1)
    
    precision <- ifelse(TP+FP > 0, TP/(TP+FP), NA)
    recall    <- ifelse(TP+FN > 0, TP/(TP+FN), NA)
    
    f1 <- ifelse(!is.na(precision) & !is.na(recall) &
                   precision + recall > 0,
                 2*precision*recall/(precision+recall),
                 NA)
    
    data.table(threshold=t, f1=f1)
  }))
}

compute_pr_curve <- function(pred, thresholds) {
  
  df <- pred_to_table(pred)
  truth <- as.numeric(as.character(df$truth))
  probs <- df$prob.1
  
  rbindlist(lapply(thresholds, function(t) {
    
    pred_label <- probs >= t
    
    TP <- sum(pred_label & truth == 1)
    FP <- sum(pred_label & truth == 0)
    FN <- sum(!pred_label & truth == 1)
    
    precision <- ifelse(TP + FP > 0, TP / (TP + FP), NA)
    recall    <- ifelse(TP + FN > 0, TP / (TP + FN), NA)
    
    data.table(threshold = t, precision = precision, recall = recall)
  }))
}

### ... Build curves
build_roc_curves <- function(pred_list) {
  lapply(pred_list, function(pred) {
    df <- pred_to_table(pred)
    truth <- as.numeric(as.character(df$truth)) ## as.numeric(df$truth == "1")
    probs <- df$prob.1
    if (length(unique(truth)) < 2) return(NULL)
    roc(truth, probs, smooth = FALSE, quiet = TRUE) # smooth = TRUE
  })
}

build_f1_curves <- function(pred_list, thresholds) {
  rbindlist(lapply(seq_along(pred_list), function(i) {
    df <- compute_f1_curve(pred_list[[i]], thresholds)
    df[, CV := names(pred_list)[i]]
    df
  }))
}

build_pr_curves <- function(pred_list, thresholds) {
  
  rbindlist(lapply(seq_along(pred_list), function(i) {
    
    df <- compute_pr_curve(pred_list[[i]], thresholds)
    df[, CV := names(pred_list)[i]]
    df
  }))
}

### ... Optimal thresholds
extract_optimal_f1_summary <- function(pred_list,
                                       thresholds = seq(0.05, 0.5, by = 0.01)) {
  
  f1_curves <- build_f1_curves(pred_list, thresholds)
  f1_curves <- f1_curves[is.finite(f1)]
  
  f1_summary <- f1_curves[
    ,
    .(
      mean_F1 = mean(f1, na.rm = TRUE),
      sd_F1   = sd(f1, na.rm = TRUE)
    ),
    by = threshold
  ]
  
  best <- f1_summary[mean_F1 == max(mean_F1)][1]
  
  data.table(
    threshold = best$threshold,
    F1_opt    = best$mean_F1,
    F1_sd     = best$sd_F1
  )
}

extract_optimal_pr_summary <- function(pred_list,
                                       thresholds = seq(0.05, 0.5, by = 0.01)) {
  
  pr_curves <- build_pr_curves(pred_list, thresholds)
  
  pr_curves[, f1 :=
              ifelse(
                is.finite(precision) & is.finite(recall) & (precision + recall > 0),
                2 * precision * recall / (precision + recall),
                NA_real_
              )
  ]
  
  pr_curves <- pr_curves[is.finite(f1)]
  
  pr_summary <- pr_curves[
    ,
    .(mean_F1 = mean(f1, na.rm = TRUE)),
    by = threshold
  ]
  
  best <- pr_summary[mean_F1 == max(mean_F1)][1]
  
  data.table(
    threshold = best$threshold,
    F1_PR_opt = best$mean_F1
  )
}

### ... Evaluation metrics
compute_eval_metrics_cv <- function(results, measures, msr_names, dsm_label,
                                    thresholds = seq(0.05, 0.5, by = 0.01)) {
  
  list(
    dsm_label = dsm_label,
    
    ## Cross‑validated metrics
    msr_train = compute_cv_scores(results$preds_train, measures, msr_names),
    msr_test  = compute_cv_scores(results$preds_test, measures, msr_names),
    
    ## ROC curves
    roc_train = build_roc_curves(results$preds_train),
    roc_test  = build_roc_curves(results$preds_test),
    
    ## Threshold optimisation
    f1_opt_test = extract_optimal_f1_summary(
      results$preds_test,
      thresholds
    ),
    
    pr_opt_test = extract_optimal_pr_summary(
      results$preds_test,
      thresholds
    )
  )
}

build_eval_report_table <- function(cancer, dsm, approach, feature_model, learner, n_features, weight, tmsr,
                                    metrics_dt, f1_opt, pr_opt, high_prec) {
  
  ## Ensure LONG format
  if (!("Metric" %in% names(metrics_dt))) {
    metrics_dt <- melt(metrics_dt, id.vars = "CV", variable.name = "Metric", value.name = "Value")
    }
  
  ## Model label (still useful for quick plotting / grouping)
  model_id <- paste(approach, feature_model, learner, sep = "_")
  
  data.table(
    
    ## IDENTIFIERS
    Cancer = cancer,
    DSM = dsm,
    Approach = approach,
    FeatureModel = feature_model,
    TotalFeatures = n_features,
    Learner = learner,
    Weight = weight,
    
    ## MODEL INFO
    ModelID = model_id,
    TuneMSR = tmsr,
    
    ## THRESHOLDS
    Threshold_F1_opt = f1_opt$threshold,
    F1_opt = f1_opt$F1_opt,
    F1_sd = f1_opt$F1_sd,
    
    Threshold_PR_opt = pr_opt$threshold,
    F1_PR_opt = pr_opt$F1_PR_opt,
    
    Threshold_HP_opt = if (!is.null(high_prec)) high_prec$threshold else NA,
    
    ## CORE METRICS
    ROC_AUC_mean = mean(metrics_dt[Metric == "ROC_AUC", Value], na.rm = TRUE),
    ROC_AUC_sd = sd(metrics_dt[Metric == "ROC_AUC", Value], na.rm = TRUE),
    
    PR_AUC_mean = mean(metrics_dt[Metric %in% c("PR_AUC", "PRAUC"), Value], na.rm = TRUE),
    PR_AUC_sd = sd(metrics_dt[Metric %in% c("PR_AUC", "PRAUC"), Value], na.rm = TRUE),
    
    Accuracy = mean(metrics_dt[Metric == "Accuracy", Value], na.rm = TRUE),
    Precision_macro = mean(metrics_dt[Metric == "Precision_macro", Value], na.rm = TRUE),
    Recall_macro = mean(metrics_dt[Metric == "Recall_macro", Value], na.rm = TRUE),
    F1_macro = mean(metrics_dt[Metric == "F1_macro", Value], na.rm = TRUE)
  )
}

## 5. Thresholds and confusion -----------------------------------------------------------------------------------------
select_high_precision_threshold <- function(pred_dt, min_precision = 0.9, thresholds = seq(0.01, 0.99, by = 0.01)) {
  
  result <- rbindlist(lapply(thresholds, function(t) {
    
    pred_label <- pred_dt$prob.1 >= t
    truth <- as.numeric(as.character(pred_dt$Actual))
    
    TP <- sum(pred_label & truth == 1)
    FP <- sum(pred_label & truth == 0)
    
    precision <- ifelse(TP + FP > 0, TP / (TP + FP), NA)
    
    data.table(threshold = t, precision = precision)
  }))
  
  result <- result[precision >= min_precision]
  
  if (nrow(result) == 0) return(NULL)
  
  result[order(-precision)][1]
}

confusion_from_probs <- function(pred_dt, threshold) {
  copy(pred_dt)[
    , Predicted := factor(as.integer(prob.1 >= threshold), levels = c(0, 1))
  ][
    , .(Count = .N), by = .(Actual, Predicted, DSM)
  ]
}

build_test_prediction_table <- function(preds_test, dsm_label) {
  rbindlist(lapply(seq_along(preds_test), function(i) {
    p <- preds_test[[i]]
    data.table(
      row_id = p$row_ids,
      Actual = p$truth,
      prob.1 = p$prob[, "1"],
      CV     = names(preds_test)[i],
      DSM    = dsm_label
    )
  }))
}

## 6. Feature importance -----------------------------------------------------------------------------------------------
extract_feature_importance <- function(results, dsm_approach, learner_id) {
  
  require(data.table)
  
  imps <- list()
  
  for (i in seq_along(results$tuned_models)) {
    
    at <- results$tuned_models[[i]]
    
    # FIXED ACCESS
    # learner <- tryCatch(at$learner, error = function(e) NULL)
    # model   <- tryCatch(at$learner$model, error = function(e) NULL)
    
    learner <- at$learner
    model   <- learner$model
    
    if ("learner" %in% names(model)) {
      model <- model$learner$model
    }
    
    
    if (is.null(model)) {
      warning(paste("Fold", i, "- trained model is NULL"))
      next
    }
    
    imp <- NULL
    
    # ---- RF ----
    if (learner_id == "RF") {
      
      vi <- model$variable.importance
      
      # cat("Fold", i, "- importance length:", length(vi), "\n")
      # cat("Fold", i, "- nonzero:", sum(vi > 0), "\n")
      
      if (!is.null(vi) && length(vi) > 0 && any(vi != 0)) {
        imp <- data.table(
          feature = names(vi),
          importance = as.numeric(vi)
        )
      } else {
        warning(paste("Fold", i, "- RF importance missing"))
      }
    }
    
    # ---- Elastic Net ----
    if (learner_id == "EN") {
      # coefs <- as.matrix(coef(model))
      # valid <- (coefs[, 1] != 0) & (rownames(coefs) != "(Intercept)")
      # 
      # imp <- data.table(feature = rownames(coefs)[valid],
      #                   importance = abs(coefs[valid, 1]))
      imp <- tryCatch({
        coefs <- as.matrix(coef(model))

        data.table(
          feature = rownames(coefs),
          importance = abs(coefs[, 1])
        )[feature != "(Intercept)"]

      }, error = function(e) NULL)
    }
    
    # ---- XGBoost ----
    if (learner_id == "XGB") {
      
      imp <- tryCatch({
        
        imp_dt <- xgboost::xgb.importance(model = model)
        setDT(imp_dt)
        
        setnames(imp_dt, tolower(names(imp_dt)))
        
        imp_dt[, importance := gain]
        imp_dt[, .(feature, importance)]
        
      }, error = function(e) NULL)
    }
    
    if (!is.null(imp) && nrow(imp) > 0) {
      imp[, CV := names(results$tuned_models)[i]]
      imp[, DSM  := dsm_approach]
      imps[[i]] <- imp
    }
  }
  
  if (length(imps) == 0) {
    warning("No importance extracted across folds")
    return(data.table(feature = character(), importance = numeric()))
  }
  
  rbindlist(imps, fill = TRUE)
}

aggregate_importance <- function(imp_df) {
  imp_df[, .(mean_importance = mean(importance),
             sd_importance = sd(importance),
             n_CV = .N), by = .(feature, DSM)]
}


## 7. Specific RFE feature extraction ----------------------------------------------------------------------------------
extract_rfe_features <- function(results) {
  
  feature_list <- lapply(results$tuned_models, function(m) {
    
    model <- m$learner$model
    
    if ("learner" %in% names(model)) {
      model <- model$learner$model
      }
    
    feats <- tryCatch({
      model$fselect_result$features
      }, error = function(e) NULL)
    
    if (is.null(feats)) return(character(0))
    feats
    })
  
  feature_dt <- rbindlist(lapply(names(feature_list), function(fold) {
    data.table(fold = fold, feature = feature_list[[fold]])
    }))
  
  if (nrow(feature_dt) == 0) {
    return(list(per_fold = data.table(), stability = data.table()))
    }
  
  feature_stability <- feature_dt[, .N, by = feature][order(-N)]
  
  list(per_fold = feature_dt, stability = feature_stability)
  }


## 8. Saving and output ------------------------------------------------------------------------------------------------
save_dsm_object <- function(obj, run_path, section, filename) {
  
  out_dir <- file.path(run_path, section)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  outfile <- file.path(out_dir, paste0(filename, ".rds"))
  
  if (file.exists(outfile)) {
    stop("Refusing to overwrite existing file:\n", outfile)
  }
  
  saveRDS(obj, outfile)
}

save_run_metadata <- function(run_path, metadata) {
  
  meta_dir <- file.path(run_path, "metadata")
  dir.create(meta_dir, showWarnings = FALSE, recursive = TRUE)
  
  saveRDS(metadata, file = file.path(meta_dir, "config.rds"))
  
  writeLines(capture.output(sessionInfo()),
             file.path(meta_dir, "sessionInfo.txt"))
}


## 9. EVALUATION -------------------------------------------------------------------------------------------------------

read_summary_only <- function(run_path) {
  
  f <- list.files(file.path(run_path, "evaluation/metrics"), pattern = "summary_table", full.names = TRUE)
  
  if (length(f)) {
    dt <- readRDS(f[1])
    dt[, run := basename(run_path)]
    return(dt)
  } else {
    return(NULL)
  }
}

get_all_runs <- function(base_path, cancer) {
  
  model_path <- file.path(base_path, "004_slmodels", cancer, "04_models")
  
  dirs <- list.dirs(model_path, recursive = TRUE, full.names = TRUE)
  
  dirs[grepl("job|local_", dirs)]
}

read_metadata <- function(run_path) {
  
  f <- file.path(run_path, "metadata", "config.rds")
  
  if (file.exists(f)) {
    meta <- readRDS(f)
    return(as.data.table(meta))
  } else {
    return(NULL)
  }
}

theme_sl <- function() {
  
  theme_classic(base_size = 12) +
    theme(plot.title = element_text(size = 14, face = "bold", hjust = 0),
          plot.subtitle = element_text(size = 10, colour = "grey30"),
          axis.title = element_text(face = "bold"),
          axis.text = element_text(colour = "black"),
          panel.grid.minor = element_blank(),
          legend.position = "top",
          legend.title = element_text(face = "bold"),
          strip.text = element_text(face = "bold", size = 12))
}

text_col <- function(bg) {
  
  rgb <- col2rgb(bg)
  
  luminance <- (0.299 * rgb[1] + 0.587 * rgb[2] + 0.114 * rgb[3]) / 255
  ifelse(luminance > 0.6, "black", "white")
}

plot_progression <- function(models, title, metric = "PR_AUC_mean") {
  
  dt <- summary_dt[FeatureModel %in% models & Weight == "notW"]
  
  dt[, FeatureModel := factor(FeatureModel, levels = models)]
  dt[, ModelLabel := factor(label_map[as.character(FeatureModel)], levels = label_map[models])]
  
  ggplot(dt, aes(x = ModelLabel, y = get(metric), color = Learner, group = Learner)) +
    geom_line(linewidth = 0.8, alpha = 0.8) +
    geom_point(size = 3) +
    facet_wrap(~DSM) +
    scale_color_manual(values = learner_table_colors) +
    # coord_flip() +
    theme_sl() +
    theme(legend.position = "top",
          strip.text = element_text(face = "bold"),
          axis.title.y = element_blank()) +
    labs(title = title, y = gsub("_", "-", metric), color = "Learner")
}

plot_single_additions <- function(models){
  
  baseline <- models[1]
  
  dt <- copy(summary_dt[FeatureModel %in% models & Weight == "notW"])
  
  b <- dt[FeatureModel == baseline, .(Cancer, DSM, Learner, baseline_auc = PR_AUC_mean)]
  
  dt <- merge(dt, b, by = c("Cancer","DSM","Learner"))
  
  dt[, DeltaPR := PR_AUC_mean - baseline_auc]
  
  ggplot(dt[FeatureModel != baseline], aes(DeltaPR, factor(label_map[FeatureModel], levels = rev(label_map[models[-1]])),
                                           color = Learner)) +
    geom_point(size = 3) +
    geom_vline(xintercept = 0, lty = 2) +
    facet_wrap(~DSM) +
    scale_color_manual(values = learner_colors)
  
}

plot_delta <- function(models){
  
  baseline <- models[1]
  
  dt <- copy(summary_dt[FeatureModel %in% models])
  
  base <- dt[FeatureModel == baseline, .(DSM, Learner, ref = PR_AUC_mean)]
  
  dt <- merge(dt, base, by = c("DSM","Learner"))
  
  dt[, DeltaPR := PR_AUC_mean - ref]
  
  ggplot(dt[FeatureModel != baseline],aes(DeltaPR, factor(label_map_short[FeatureModel]), colour = Learner)) +
    geom_vline(xintercept = 0, linetype = 2) +
    geom_point(size = 3) +
    facet_wrap(~DSM) +
    scale_color_manual(values = learner_colors)
}


theme_gt_sl <- function(gt_tbl, col_header = header_color, col_first = firstcol_color, header_text  = "white",
                        row_padding = 7, firstcol_align = "left", othercols_align = "left") {
  
  first_col <- names(gt_tbl[["_data"]])[1]
  other_cols <- names(gt_tbl[["_data"]])[-1]
  
  gt_tbl %>%
    tab_options(table.border.top.color = "white",
                table.border.bottom.color = "white",
                table.font.size = px(24),
                heading.align = "left",
                column_labels.font.weight = "bold",
                data_row.padding = px(row_padding),
                column_labels.padding = px(row_padding)
                # 
                # data_row.padding = px(5)
    ) %>%
    tab_style(style = list(cell_fill(color = col_header),
                           cell_text(color = header_text, weight = "bold")),
              locations = cells_column_labels()) %>%
    tab_style(style = list(cell_fill(color = col_first),
                           cell_text(weight = "bold")),
              locations = cells_body(columns = all_of(first_col))) %>%
    cols_align(align = firstcol_align, columns = all_of(first_col)) %>%
    cols_align(align = othercols_align, columns = all_of(other_cols)) %>%
    opt_row_striping()
}


theme_gt_omics <- function(gt_tbl, color, row_padding = 7){
  gt_tbl %>%
    theme_gt_sl(
      col_header = color, col_first = scales::alpha(color, .15), row_padding = row_padding)
}


theme_gt_resource <- function(gt_tbl, color){
  
  gt_tbl %>%
    cols_align(align = "center", columns = everything()) %>%
    tab_style(style = list(cell_fill(color = color),
                           cell_text(color = "white",weight = "bold")),
              locations = cells_column_labels()) %>%
    tab_style(style = cell_text(weight = "bold"),
              locations = cells_body(columns = 1)) %>%
    opt_row_striping()
}


theme_gt_report <- function(gt_tbl, stripe_color = "#F2F2F2", font_size = 18, row_padding = 8,
                            firstcol_align = "left", othercols_align = "center"){
  
  first_col <- names(gt_tbl[["_data"]])[1]
  other_cols <- names(gt_tbl[["_data"]])[-1]
  
  gt_tbl %>%
    
    # column labels
    tab_style(style = list(cell_fill(color = "white"), cell_text(weight = "bold")),
              locations = cells_column_labels()) %>%
    
    # first column bold
    tab_style(style = cell_text(weight = "bold"),
              locations = cells_body(columns = all_of(first_col))) %>%
    
    # explicit striping
    # tab_style(style = cell_fill(color = stripe_color),
    #           locations = cells_body(rows = seq(1, nrow(gt_tbl[["_data"]]), 2))) %>%
    opt_row_striping() %>%
    
    cols_align(align = firstcol_align, columns = all_of(first_col)) %>%
    cols_align(align = othercols_align, columns = all_of(other_cols)) %>%
    tab_options(table.font.size = px(font_size),
                data_row.padding = px(row_padding),
                column_labels.font.weight = "bold",
                column_labels.padding = px(row_padding))
}

add_report_spanner <- function(gt_tbl, label, color){
  
  gt_tbl %>%
    tab_spanner(label = label, columns = everything()) %>%
    tab_style(style = list(cell_fill(color = color),
                           cell_text(color = "white", weight = "bold",size = px(24))),
              locations = cells_column_spanners())
}


