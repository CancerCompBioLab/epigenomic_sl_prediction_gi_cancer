## 0. General ----
### ... Negate in function
"%!in%" <- Negate("%in%")

## 1. Path and Run control ----
strip_cv_prefix <- function(x) {
  names(x) <- sub("^[^_]+_", "", names(x))
  x
  }

build_run_path <- function(base_results_path, cancer_type, model, tmsr, weight_flag, run_id) {
  
  # --- HARD GUARDS ---
  if (grepl("/MODELS(/|$)", base_results_path)) {
    stop("base_results_path already contains 'MODELS':\n", base_results_path)
    }
  
  if (grepl("/SCREENED_MODELS(/|$)", base_results_path)) {
    stop("base_results_path already contains 'SCREENED_MODELS':\n", base_results_path)
    }
  
  file.path(base_results_path, "004_slmodels", cancer_type, "MODELS",
            model, tmsr, weight_flag, run_id)
  }

# build_runscreen_path <- function(base_results_path, cancer_type, dsm_approach, learner, tmsr, run_id) {
#   
#   if (grepl("/MODELS(/|$)", base_results_path)) {
#     stop("base_results_path already contains 'MODELS':\n", base_results_path)
#     }
#   
#   if (grepl("/SCREENED_MODELS(/|$)", base_results_path)) {
#     stop("base_results_path already contains 'SCREENED_MODELS':\n", base_results_path)
#     }
#   
#   file.path(base_results_path, "004_slmodels", cancer_type, "SCREENED_MODELS",
#             dsm_approach, learner, tmsr, run_id)
# }

build_runscreen_path <- function(base_results_path, cancer_type, models_approach = "SCREENED_MODELS",
                                 dsm_approach, is_correlated, learner, tmsr, run_id) {
  
  
  model_tag <- if (is_correlated) {
    paste0("corr_", learner)
    } else {
      learner
      }
  
  file.path(base_results_path, "004_slmodels", cancer_type, models_approach, dsm_approach,
            model_tag, tmsr, run_id)
}

assert_no_nested_models <- function(run_path) {
  
  # Detect MODELS/MODELS or SCREENED_MODELS/SCREENED_MODELS anywhere
  if (grepl("/MODELS/.*/MODELS", run_path)) {
    stop(
      "❌ Invalid run_path: nested MODELS detected.\n",
      "run_path = ", run_path,
      "\nThis indicates an incorrect base_results_path or path builder."
    )
  }
  
  if (grepl("/SCREENED_MODELS/.*/SCREENED_MODELS", run_path)) {
    stop(
      "❌ Invalid run_path: nested SCREENED_MODELS detected.\n",
      "run_path = ", run_path,
      "\nThis indicates an incorrect base_results_path or path builder."
    )
  }
  
  invisible(TRUE)
}

# build_run_path <- function(base_results_path, cancer_type, model, tmsr, weight_flag, run_id) {
#   file.path(base_results_path, "004_slmodels", cancer_type, "MODELS", model, tmsr, weight_flag, run_id)
#   }
# 
# build_runscreen_path <- function(base_results_path, cancer_type, dsm_approach, learner, tmsr, run_id) {
#   file.path(base_results_path, "004_slmodels", cancer_type, "SCREENED_MODELS", dsm_approach, learner, tmsr, run_id)
# }

ensure_run_structure <- function(run_path) {
  dirs <- c("trained_model", "EVAL", "PLOTS", "IMPperCV", "IMPsummary", "METADATA")
  
  for (d in dirs) {
    dir.create(file.path(run_path, d), recursive = TRUE, showWarnings = FALSE)
    }
}

ensure_run_structure_dsl <- function(run_path) {
  dir.create(file.path(run_path), recursive = TRUE, showWarnings = FALSE)
}

assert_run_path_is_new <- function(run_path) {
  if (dir.exists(run_path)) {
    stop("Run directory already exists:\n", run_path, "\n\n",
         "Refusing to overwrite results.\n",
         "Use a different run_id or remove the directory explicitly.")
    }
  }

## 2. Feature-model specification -----
resolve_model_features <- function(feature_families, model_definition) {
  missing <- setdiff(model_definition, names(feature_families))
  if (length(missing) > 0)
    stop("Unknown families requested: ", paste(missing, collapse = ", "))
  unique(unlist(feature_families[model_definition], use.names = FALSE))
}

## 3. Task and data preparation -----
build_dsm_tasks_rf <- function(df, selected_features, dsm_cols, dsm_mode) {
  
  tasks <- vector("list", length(dsm_cols))
  names(tasks) <- dsm_cols
  
  for (i in seq_along(dsm_cols)) {
    
    dt <- copy(df)
    
    # Identify split for this CV
    dt[, split_dsm := as.character(get(dsm_cols[i]))]
    
    # EXCLUDE the other DSM completely
    dt <- dt[split_dsm %in% c("train", dsm_mode)]
    stopifnot(all(unique(dt$split_dsm) %in% c("train", dsm_mode)))
    
    # DSM-specific binary target
    # dt[, myclass := factor(ifelse(split_dsm == dsm_mode, 1, 0), levels = c(0, 1))]
    dt[, myclass := factor(myclass, levels = c(0, 1))]
    
    keep_cols <- c(selected_features, "myclass", "split_dsm")
    dt <- dt[, ..keep_cols]
    
    task <- TaskClassif$new(id = dsm_cols[i],
                            backend = dt,
                            target = "myclass",
                            positive = "1")
    
    task$col_roles$feature <- setdiff(task$col_roles$feature, "split_dsm")
    tasks[[i]] <- task
  }
  
  tasks
}

build_dsm_tasks <- function(df, selected_features, dsm_cols, dsm_approach) {
  
  tasks <- vector("list", length(dsm_cols))
  names(tasks) <- dsm_cols
  
  for (i in seq_along(dsm_cols)) {
    
    dsm_col <- dsm_cols[i]
    current_features <- selected_features[[dsm_col]]
    
    stopifnot(!is.null(current_features))
    
    dt <- copy(df)
    
    # Identify split for this CV
    dt[, split_dsm := as.character(get(dsm_col))]
    
    # Keep only train + current test DSM
    dt <- dt[split_dsm %in% c("train", dsm_approach)]
    
    # Ensure target is correctly encoded
    dt[, myclass := factor(myclass, levels = c(0, 1))]
    
    keep_cols <- c(current_features, "myclass", "split_dsm")
    dt <- dt[, ..keep_cols]
    
    task <- TaskClassif$new(
      id = dsm_col,
      backend = dt,
      target = "myclass",
      positive = "1"
    )
    
    # Explicitly remove split column from features
    task$col_roles$feature <- setdiff(task$col_roles$feature, "split_dsm")
    
    tasks[[i]] <- task
  }
  
  tasks
}

get_dsm_splitids <- function(task, dsm_mode = c("DSM1","DSM2","DSM3")) {
  dsm_mode <- match.arg(dsm_mode)
  s <- task$data(cols = "split_dsm")$split_dsm
  list(train = which(s == "train"),
       test = which(s == dsm_mode))
}

get_dsm_training_data <- function(df, selected_features, dsm_col, dsm_mode) {
  
  dt <- copy(df)
  dt[, split_dsm := as.character(get(dsm_col))]
  
  # Training only
  train_dt <- dt[split_dsm == "train"]
  
  x <- as.matrix(train_dt[, ..selected_features])
  y <- as.numeric(as.character(train_dt$myclass))  # 0 / 1
  
  list(x = x, y = y)
}

## 4. Model construction and training -----
elastic_net_screen <- function(x, y, pos_weight = 5, alpha = 0.7) {
  
  weights <- ifelse(y == 1, pos_weight, 1)
  
  cvfit <- cv.glmnet(x, y, family = "binomial",
                     alpha = alpha, weights = weights,
                     standardize = TRUE, nfolds = 5,
                     type.measure = "auc")
  
  # lambda.1se gives stronger regularization (good for screening)
  coefs <- coef(cvfit, s = "lambda.1se")
  
  nonzero <- which(coefs[-1, 1] != 0)  # exclude intercept
  selected_features <- rownames(coefs)[-1][nonzero]
  
  selected_features
}

screen_features_per_dsm <- function(df, selected_features, dsm_cols, dsm_mode) {
  
  screened <- list()
  
  for (dsm in dsm_cols) {
    
    dat <- get_dsm_training_data(df = df, selected_features = selected_features,
                                 dsm_col = dsm, dsm_mode = dsm_mode)
    
    screened[[dsm]] <- elastic_net_screen(x = dat$x, y = dat$y, pos_weight = 5, alpha = 0.7)
    
    message("DSM ", dsm, ": kept ", length(screened[[dsm]]), " features")
  }
  
  screened
}

build_cv_autotuners <- function(nfolds = 5, seed0 = 1000, tmsr_name, use_weights = FALSE,
                                class_weights = NULL) {
  
  lapply(seq_len(nfolds), function(i) {
    
    learner <- lrn("classif.ranger", predict_type = "prob", importance = "impurity",
                   num.trees = 300,
                   seed = seed0 + i,
                   mtry.ratio = to_tune(0.2, 0.8),
                   min.node.size = to_tune(p_int(1, 10)),
                   sample.fraction = to_tune(0.5, 1.0),
                   replace = TRUE)
    
    if (use_weights) { 
      stopifnot(!is.null(class_weights))
      learner$param_set$values$class.weights <- class_weights
    }
    
    auto_tuner(learner = learner,
               tuner = tnr("random_search", batch_size = 10),
               resampling = rsmp("cv", folds = 5),
               measure = tmsr_name,
               term_evals = 25)
  })
}

build_cv_autotuners_ranger_no <- function(nfolds, tmsr) {
  
  lapply(seq_len(nfolds), function(i) {
    
    learner <- lrn("classif.ranger", predict_type = "prob", importance = "impurity",
                   num.trees = 300, replace = TRUE)
    
    learner$param_set$values <- list(mtry.ratio = to_tune(0.2, 0.8),
                                     min.node.size  = to_tune(p_int(1, 10)),
                                     sample.fraction = to_tune(0.5, 1.0))
    
    auto_tuner(learner = learner,
               tuner = tnr("random_search", batch_size = 10),
               resampling = rsmp("cv", folds = 5),
               measure = tmsr,
               term_evals = 25)
  })
}

build_cv_autotuners_ranger <- function(nfolds, tmsr, seed0 = 1000) {
  
  lapply(seq_len(nfolds), function(i) {
    
    learner <- lrn(
      "classif.ranger",
      predict_type = "prob",
      importance = "impurity",
      num.trees = 300,
      seed = seed0 + i,
      mtry.ratio = to_tune(0.2, 0.8),
      min.node.size = to_tune(p_int(1, 10)),
      sample.fraction = to_tune(0.5, 1.0),
      replace = TRUE
    )
    
    auto_tuner(
      learner = learner,
      tuner = tnr("random_search", batch_size = 10),
      resampling = rsmp("cv", folds = 5),
      measure = tmsr,
      term_evals = 25
    )
  })
}

build_cv_autotuners_glmnet <- function(nfolds, tmsr) {
  
  lapply(seq_len(nfolds), function(i) {
    
    learner <- lrn(
      "classif.glmnet",
      predict_type = "prob"
    )
    
    ## ONLY tune alpha
    learner$param_set$values <- list(
      alpha = to_tune(0.5, 1.0)
    )
    
    auto_tuner(
      learner = learner,
      tuner = tnr("random_search", batch_size = 10),
      resampling = rsmp("cv", folds = 5),
      measure = tmsr,
      term_evals = 25
    )
  })
}

build_cv_autotuners_xgboost <- function(nfolds, tmsr) {
  
  lapply(seq_len(nfolds), function(i) {
    
    learner <- lrn(
      "classif.xgboost",
      predict_type = "prob",
      booster = "gbtree",
      nthread = 1
    )
    
    # ✅ OVERWRITE existing parameters (no duplication)
    learner$param_set$values$nrounds          <- to_tune(100, 300)
    learner$param_set$values$eta              <- to_tune(0.03, 0.3, logscale = TRUE)
    learner$param_set$values$max_depth        <- to_tune(3, 6)
    learner$param_set$values$min_child_weight <- to_tune(1, 10)
    learner$param_set$values$subsample        <- to_tune(0.6, 1.0)
    learner$param_set$values$colsample_bytree <- to_tune(0.6, 1.0)
    
    auto_tuner(
      learner = learner,
      tuner = tnr("random_search", batch_size = 10),
      resampling = rsmp("cv", folds = 5),
      measure = tmsr,
      term_evals = 25
    )
  })
}

build_cv_autotuners_svm <- function(nfolds, tmsr) {
  
  lapply(seq_len(nfolds), function(i) {
    
    learner <- lrn(
      "classif.liblinear",
      predict_type = "prob"
    )
    
    learner$param_set$values <- list(
      cost = to_tune(1e-3, 1e3, logscale = TRUE)
    )
    
    auto_tuner(
      learner = learner,
      tuner = tnr("random_search", batch_size = 10),
      resampling = rsmp("cv", folds = 5),
      measure = tmsr,
      term_evals = 25
    )
  })
}

# build_cv_autotuners_svm <- function(nfolds, tmsr) {
#   
#   lapply(seq_len(nfolds), function(i) {
#     
#     learner <- lrn(
#       "classif.svm",
#       kernel = "linear",
#       predict_type = "prob"
#     )
#     
#     ## Fix type explicitly in param_set$values
#     learner$param_set$values <- list(
#       type = "C-classification",        # REQUIRED
#       cost = to_tune(1e-3, 1e3, logscale = TRUE)
#     )
#     
#     auto_tuner(
#       learner = learner,
#       tuner = tnr("random_search", batch_size = 10),
#       resampling = rsmp("cv", folds = 5),
#       measure = tmsr,
#       term_evals = 25
#     )
#   })
# }

train_dsm_models <- function(tasks, autotuners, dsm_mode) {
  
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

## 5. Evaluation and metric computation -----
pred_to_table <- function(pred) {
  df <- as.data.table(pred)
  df[, truth := factor(truth, levels = c("0","1"))]
  df[, response := factor(response, levels = c("0","1"))]
  df
}

# compute_cv_scores <- function(pred_list, measures) {
#   rbindlist(lapply(seq_along(pred_list), function(i) {
#     data.table(fold = names(pred_list)[i],
#                t(sapply(measures, function(m) pred_list[[i]]$score(msr(m)))))
#   })) %>% setNames(c("CV", msr_names))
# }

compute_cv_scores <- function(pred_list, measures) {
  
  rbindlist(lapply(seq_along(pred_list), function(i) {
    
    scores <- sapply(measures, function(m) {
      val <- pred_list[[i]]$score(m)
      
      # ✅ FORCE SCALAR OUTPUT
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
    TP <- sum(pred_label & truth)
    FP <- sum(pred_label & !truth)
    FN <- sum(!pred_label & truth)
    
    precision <- ifelse(TP+FP > 0, TP/(TP+FP), NA)
    recall    <- ifelse(TP+FN > 0, TP/(TP+FN), NA)
    
    f1 <- ifelse(!is.na(precision) & !is.na(recall) &
                   precision + recall > 0,
                 2*precision*recall/(precision+recall),
                 NA)
    
    data.table(threshold=t, f1=f1)
  }))
}

compute_pr_curve <- function(pred, thresholds = seq(0.001, 0.999, by = 0.001)) {
  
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

# build_evaluation_summary <- function(results, dsm_label, measures,
#                                      thresholds = seq(0.01, 0.99, 0.01)) {
#   
#   list(dsm_label = dsm_label,
#        msr_train = compute_cv_scores(results$preds_train, measures),
#        msr_test = compute_cv_scores(results$preds_test, measures),
#        roc_train = build_roc_curves(results$preds_train),
#        roc_test = build_roc_curves(results$preds_test))
# }

build_evaluation_summary <- function(results, dsm_label, measures,
                                     thresholds = seq(0.05, 0.5, by = 0.01)) {
  
  list(
    dsm_label = dsm_label,
    
    ## Cross‑validated metrics
    msr_train = compute_cv_scores(results$preds_train, measures),
    msr_test  = compute_cv_scores(results$preds_test, measures),
    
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
# build_evaluation_summary <- function(results, dsm_label, measures,
#                                      thresholds = seq(0.05, 0.5, by = 0.01)) {
#   
#   f1_opt_test <- extract_optimal_f1_summary(
#     results$preds_test,
#     thresholds
#   )
#   
#   pr_opt_test <- extract_optimal_pr_summary(
#     results$preds_test,
#     thresholds
#   )
#   
#   list(
#     dsm_label = dsm_label,
#     
#     msr_train = compute_cv_scores(results$preds_train, measures),
#     msr_test  = compute_cv_scores(results$preds_test, measures),
#     
#     roc_train = build_roc_curves(results$preds_train),
#     roc_test  = build_roc_curves(results$preds_test),
#     
#     f1_opt_test = f1_opt_test,
#     pr_opt_test = pr_opt_test
#   )
# }
# 
# build_eval_summary_table <- function(metrics_dt, f1_opt, pr_opt,
#                                      cancer, model, weight, dsm, tmsr) {
#   
#   ## ---- ensure LONG format (Metric / Value)
#   if (!("Metric" %in% names(metrics_dt))) {
#     metrics_dt <- melt(metrics_dt, id.vars = "CV", variable.name = "Metric", value.name = "Value")
#   }
#   
#   data.table(
#     Cancer = cancer,
#     ModelW = if (weight == "notW") model else paste0(model, "_", weight),
#     DSM = dsm,
#     TuneMSR = tmsr,
#     
#     Threshold_F1 = f1_opt$threshold,
#     F1_opt       = f1_opt$F1_opt,
#     F1_sd        = f1_opt$F1_sd,
#     
#     Threshold_PR = pr_opt$threshold,
#     F1_PR_opt    = pr_opt$F1_PR_opt,
#     
#     ROC_AUC = metrics_dt[Metric == "ROC_AUC", Value],
#     PR_AUC  = metrics_dt[Metric %in% c("PR_AUC", "PRAUC"), Value]
#   )
# }

build_eval_summary_table <- function(metrics_dt, f1_opt, pr_opt,
                                     cancer, model_id, weight, dsm, tmsr) {
  
  ## ---- ensure LONG format (Metric / Value)
  if (!("Metric" %in% names(metrics_dt))) {
    metrics_dt <- melt(
      metrics_dt,
      id.vars = "CV",
      variable.name = "Metric",
      value.name = "Value"
    )
  }
  
  data.table(
    Cancer = cancer,
    ModelW = if (weight == "notW") {
      model_id
    } else {
      paste0(model_id, "_", weight)
    },
    DSM = dsm,
    TuneMSR = tmsr,
    
    Threshold_F1 = f1_opt$threshold,
    F1_opt       = f1_opt$F1_opt,
    F1_sd        = f1_opt$F1_sd,
    
    Threshold_PR = pr_opt$threshold,
    F1_PR_opt    = pr_opt$F1_PR_opt,
    
    ROC_AUC = metrics_dt[Metric == "ROC_AUC", Value],
    PR_AUC  = metrics_dt[Metric %in% c("PR_AUC", "PRAUC"), Value]
  )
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

confusion_from_probs <- function(pred_dt, threshold) {
  pred_dt[
    , Predicted := factor(as.integer(prob.1 >= threshold), levels = c(0, 1))
  ][
    , .(Count = .N), by = .(Actual, Predicted, DSM)
  ]
}

build_confusion_table <- function(pred_list, CV_label) {
  rbindlist(lapply(seq_along(pred_list), function(i) {
    df <- pred_to_table(pred_list[[i]])
    cm <- as.data.table(table(df$response, df$truth))
    setnames(cm, c("response","truth","Freq"))
    cm[, `:=`(CV = CV_label, cviter = as.character(i))]
    cm
  }))
}

build_confusion_at_threshold <- function(pred_list, threshold, dsm_label) {
  
  rbindlist(lapply(seq_along(pred_list), function(i) {
    
    pred <- as.data.table(pred_to_table(pred_list[[i]]))
    
    # Ensure consistent column names
    setnames(pred, c(".row", "truth"), c("row_id", "Actual"), skip_absent = TRUE)
    
    # Thresholding
    pred[, Predicted := factor(
      as.integer(prob.1 >= threshold),
      levels = c(0, 1)
    )]
    
    # Confusion matrix counts
    cm <- pred[, .(Count = .N), by = .(Predicted, Actual)]
    
    cm[, `:=`(
      CV  = names(pred_list)[i],
      DSM = dsm_label
    )]
    
    cm
  }))
}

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
    df[, fold := names(pred_list)[i]]
    df
  }))
}

build_pr_curves <- function(pred_list, thresholds) {
  
  rbindlist(lapply(seq_along(pred_list), function(i) {
    
    df <- compute_pr_curve(pred_list[[i]], thresholds)
    df[, fold := names(pred_list)[i]]
    df
  }))
}

## 6. Visualization -----
plot_confusion <- function(conf_df) {
  
  ggplot(conf_df, aes(x = truth, y = response, fill = cviter, alpha = Freq)) +
    geom_tile() +
    geom_text(aes(label = Freq, color = Freq), vjust = .5, fontface = "bold", alpha = 1, size = 3) +
    scale_colour_gradient2(low = "black", high = "white") +
    scale_fill_manual(values = fold_colors) +
    scale_alpha(range=c(0.4,1)) +
    xlab("Truth") +
    ylab("Predicted") +
    theme_classic() +
    theme(legend.position = "none",
          axis.text = element_text(size = 6),
          axis.title = element_text(size = 8, face = "bold"),
          axis.text.y = element_text(angle = 90, hjust = 0.5, vjust = 0.5),
          strip.text = element_blank()) +
    facet_wrap(CV ~ cviter, ncol=5)
}

plot_roc_curves <- function(roc_list, fcolors) {
  
  roc_list <- roc_list[!sapply(roc_list, is.null)]
  
  if (length(roc_list) == 0) {
    return(
      ggplot() +
        annotate("text", x = .5, y = .5,
                 label = "No ROC curves available", size = 6) +
        theme_void()
    )
  }
  
  roc_labels <- c(
    paste0("(CV1) ", str_sub(roc_list[[1]]$auc, start = 1, end = 5), "\n",
           "(CV2) ", str_sub(roc_list[[2]]$auc, start = 1, end = 5), "\n",
           "(CV3) ", str_sub(roc_list[[3]]$auc, start = 1, end = 5), "\n",
           "(CV4) ", str_sub(roc_list[[4]]$auc, start = 1, end = 5), "\n",
           "(CV5) ", str_sub(roc_list[[5]]$auc, start = 1, end = 5)))
  
  ggroc(roc_list, legacy.axes = T) +
    scale_color_manual(values =  fcolors) +
    geom_abline(linetype="dashed", color="gray") +
    theme_classic() +
    theme(legend.title = element_blank(),
          legend.text = element_text(size = 6),
          axis.text = element_text(size = 8),
          axis.title = element_text(size = 10, face = "bold")) +
    xlab("Specificity") +
    ylab("Sensitivity") +
    annotate("text", x = 0.9, y = 0.35, label = roc_labels, size = 2) +
    guides(color = guide_legend(override.aes = list(shape = 15)))
}

plot_f1_curves <- function(f1_df, title, fold_colors) {
  
  ggplot(f1_df, aes(x = threshold, y = f1, group = fold, color = fold)) +
    geom_line(alpha = 0.8, linewidth = 1) +
    ## Mean F1 across folds
    stat_summary(aes(group = 1), fun = mean,
                 geom = "line", linetype = "dotted",
                 linewidth = 1.2, color = "black") +
    scale_color_manual(values = fold_colors) +
    theme_classic() +
    theme(legend.title = element_blank(),
          legend.text  = element_text(size = 7),
          axis.text    = element_text(size = 8),
          axis.title   = element_text(size = 9, face = "bold")) +
    labs(title = title,
         x = "Decision threshold",
         y = "F1 score")
}

plot_pr_curves <- function(pr_df, title, fold_colors) {
  
  ggplot(pr_df, aes(x = recall, y = precision, group = fold, color = fold)) +
    geom_line(alpha = 0.5, linewidth = 0.6) +
    ## Mean PR curve
    # stat_summary(aes(group = 1), fun = mean, geom = "line",
    #              linewidth = 1.3, color = "black", linetype = "dotted") +
    # geom_smooth(aes(group = 1), method = "loess", span = 0.2,
    #             se = FALSE, color = "black", linewidth = 1.4, linetype = "dotted") +
    scale_color_manual(values = fold_colors) +
    theme_classic() +
    theme(legend.title = element_blank(),
          legend.text  = element_text(size = 7),
          axis.text    = element_text(size = 8),
          axis.title   = element_text(size = 9, face = "bold")) +
    labs(title = title,
         x = "Recall",
         y = "Precision")
}

## 7. Model interpretation -----
# extract_feature_importance <- function(results, dsm_label) {
#   rbindlist(lapply(seq_along(results$tuned_models), function(i) {
#     imp <- results$tuned_models[[i]]$learner$model$variable.importance
#     data.table(feature = names(imp),
#                importance = as.numeric(imp),
#                fold = names(results$tuned_models)[i],
#                DSM = dsm_label)
#   }))
# }

# extract_feature_importance <- function(results, dsm_label) {
#   
#   rbindlist(lapply(seq_along(results$tuned_models), function(i) {
#     
#     imp <- results$tuned_models[[i]]$learner$model$variable.importance
#     
#     # ✅ REQUIRED: skip folds with no importance
#     if (is.null(imp) || length(imp) == 0) {
#       return(NULL)
#     }
#     
#     data.table(
#       feature    = names(imp),
#       importance = as.numeric(imp),
#       fold       = names(results$tuned_models)[i],
#       DSM        = dsm_label
#     )
#     
#   }), fill = TRUE)
# }

extract_feature_importance_incorrect <- function(results, dsm_approach, model_id) {
  
  require(data.table)
  
  imps <- list()
  
  for (i in seq_along(results$tuned_models)) {
    
    at <- results$tuned_models[[i]]
    
    # Unwrap AutoTuner
    learner <- at$learner
    learner <- learner$clone(deep = TRUE)
    
    
    # If GraphLearner → extract xgboost learner
    if ("GraphLearner" %in% class(learner)) {
      # find xgboost pipeop safely
      po_names <- names(learner$graph$pipeops)
      xgb_node <- po_names[grepl("xgboost", po_names)]
      
      if (length(xgb_node) > 0) {
        learner <- learner$graph$pipeops[[xgb_node]]$learner
      }
    }
    
    # model <- learner$model
    model <- tryCatch(at$learner$model, error = function(e) NULL)
    
    if (is.null(model)) {
      warning(paste("Fold", i, "- learner$model is NULL (model not stored)"))
    }
    
    imp <- NULL
    
    # ---- RF ----
    if (model_id == "RF") {
      imp <- tryCatch({
        
        if (is.null(model)) {
          warning(paste("Fold", i, "- model is NULL"))
          return(NULL)
        }
        
        if (is.null(model$variable.importance)) {
          warning(paste("Fold", i, "- importance is NULL"))
          return(NULL)
        }
        
        vi <- model$variable.importance
        
        if (length(vi) == 0) {
          warning(paste("Fold", i, "- importance vector is empty"))
          return(NULL)
        }
        
        data.table(
          feature = names(vi),
          importance = as.numeric(vi)
        )
        
      }, error = function(e) {
        warning(paste("RF importance extraction failed (fold", i, "):", e$message))
        return(NULL)
      })
    }
    
    # ---- Elastic Net ----
    if (model_id == "EN") {
      imp <- tryCatch({
        coefs <- as.matrix(coef(model))
        
        data.table(
          feature = rownames(coefs),
          importance = abs(coefs[, 1])   # ✅ use absolute coefficient
        )[feature != "(Intercept)"]
        
      }, error = function(e) NULL)
    }
    
    # ---- XGBoost ----
    if (model_id == "XGB") {
      imp <- tryCatch({
        imp_dt <- xgboost::xgb.importance(model = model)
        setDT(imp_dt)
        
        # Normalize column names
        setnames(imp_dt, tolower(names(imp_dt)))
        
        imp_dt[, importance := gain]   
        imp_dt[, .(feature, importance)] 
        
        imp_dt
      }, error = function(e) NULL)
    }
    
    if (!is.null(imp) && nrow(imp) > 0) {
      imp$fold <- names(results$tuned_models)[i]
      imp$DSM  <- dsm_approach
      imps[[i]] <- imp
    }
  }
  
  if (length(imps) == 0) {
    return(data.table(feature = character(), importance = numeric()))
  }
  
  
  imp_raw <- rbindlist(imps, fill = TRUE)
  
  return(imp_raw)
}

extract_feature_importance_no <- function(results, dsm_approach, model_id) {
  
  require(data.table)
  
  imps <- list()
  
  for (i in seq_along(results$tuned_models)) {
    
    at <- results$tuned_models[[i]]
    
    # ✅ ALWAYS go through $model
    learner <- tryCatch(at$model$learner, error = function(e) NULL)
    model   <- tryCatch(at$model$learner$model, error = function(e) NULL)
    
    if (is.null(model)) {
      warning(paste("Fold", i, "- trained model is NULL"))
      next
    }
    
    imp <- NULL
    
    # ---- RF ----
    if (model_id == "RF") {
      
      vi <- model$variable.importance
      
      if (!is.null(vi) && length(vi) > 0) {
        imp <- data.table(
          feature = names(vi),
          importance = as.numeric(vi)
        )
      } else {
        warning(paste("Fold", i, "- RF importance missing"))
      }
    }
    
    # ---- Elastic Net ----
    if (model_id == "EN") {
      imp <- tryCatch({
        coefs <- as.matrix(coef(model))
        
        data.table(
          feature = rownames(coefs),
          importance = abs(coefs[, 1])
        )[feature != "(Intercept)"]
        
      }, error = function(e) NULL)
    }
    
    # ---- XGBoost ----
    if (model_id == "XGB") {
      
      imp <- tryCatch({
        
        imp_dt <- xgboost::xgb.importance(model = model)
        setDT(imp_dt)
        
        setnames(imp_dt, tolower(names(imp_dt)))
        
        imp_dt[, importance := gain]
        imp_dt[, .(feature, importance)]
        
      }, error = function(e) NULL)
    }
    
    if (!is.null(imp) && nrow(imp) > 0) {
      imp[, fold := names(results$tuned_models)[i]]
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

extract_feature_importance <- function(results, dsm_approach, model_id) {
  
  require(data.table)
  
  imps <- list()
  
  for (i in seq_along(results$tuned_models)) {
    
    at <- results$tuned_models[[i]]
    
    # # ✅ FIXED ACCESS
    # learner <- tryCatch(at$learner, error = function(e) NULL)
    # model   <- tryCatch(at$learner$model, error = function(e) NULL)
    
    learner <- at$learner
    model   <- learner$model
    
    if (is.null(model)) {
      warning(paste("Fold", i, "- trained model is NULL"))
      next
    }
    
    imp <- NULL
    
    # ---- RF ----
    if (model_id == "RF") {
      
      vi <- model$variable.importance
      
      cat("Fold", i, "- importance length:", length(vi), "\n")
      cat("Fold", i, "- nonzero:", sum(vi > 0), "\n")
      
      if (!is.null(vi) && length(vi) > 0) {
        imp <- data.table(
          feature = names(vi),
          importance = as.numeric(vi)
        )
      } else {
        warning(paste("Fold", i, "- RF importance missing"))
      }
    }
    
    # ---- Elastic Net ----
    if (model_id == "EN") {
      imp <- tryCatch({
        coefs <- as.matrix(coef(model))
        
        data.table(
          feature = rownames(coefs),
          importance = abs(coefs[, 1])
        )[feature != "(Intercept)"]
        
      }, error = function(e) NULL)
    }
    
    # ---- XGBoost ----
    if (model_id == "XGB") {
      
      imp <- tryCatch({
        
        imp_dt <- xgboost::xgb.importance(model = model)
        setDT(imp_dt)
        
        setnames(imp_dt, tolower(names(imp_dt)))
        
        imp_dt[, importance := gain]
        imp_dt[, .(feature, importance)]
        
      }, error = function(e) NULL)
    }
    
    if (!is.null(imp) && nrow(imp) > 0) {
      imp[, fold := names(results$tuned_models)[i]]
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

aggregate_importance <- function(imp_df) {
  imp_df[, .(mean_importance = mean(importance),
             sd_importance = sd(importance),
             n_folds = .N), by = .(feature, DSM)]
}

## 8 Saving -----
# save_dsm_object <- function(obj, run_path, section, dsm) {
#   out_dir <- file.path(run_path, section)
#   dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
#   
#   saveRDS(obj, file = file.path(out_dir, paste0(dsm, ".rds")))
#   }
save_dsm_object <- function(obj, run_path, section, dsm) {
  out_dir <- file.path(run_path, section)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  outfile <- file.path(out_dir, paste0(dsm, ".rds"))
  if (file.exists(outfile)) {
    stop("Refusing to overwrite existing file:\n", outfile)
  }
  
  saveRDS(obj, outfile)
}


save_trained_model_rf <- function(trained_model, run_path, dsm) {
  
  assert_no_nested_models(run_path)
  # assert_run_path_is_new(run_path)
  
  ensure_run_structure(run_path)
  
  out_file <- file.path(run_path, "trained_model", paste0(dsm, ".rds"))
  saveRDS(trained_model, file = out_file)
  
  metadata <- list(pipeline = "MODELS", dsm = dsm, timestamp = Sys.time(), run_path = run_path)
  
  saveRDS(metadata,
          file.path(run_path, "METADATA", paste0("run_metadata_", dsm, ".rds")))
  
  invisible(TRUE)
}


save_trained_model <- function(trained_model, run_path, dsm) {
  
  ## ---- 1. Safety checks ----
  stopifnot(is.list(trained_model))
  stopifnot(is.character(dsm), length(dsm) == 1)
  
  ## ---- 2. Enforce "new run only" rule ----
  assert_run_path_is_new(run_path)
  
  ## ---- 3. Create folder structure ----
  ensure_run_structure(run_path)
  
  ## ---- 4. Save full trained model object ----
  out_file <- file.path(run_path, "trained_model", paste0(dsm, ".rds"))
  
  saveRDS(trained_model, file = out_file)
  
  ## ---- 5. Save minimal metadata (optional but recommended) ----
  metadata <- list(dsm = dsm, timestamp = Sys.time(), run_path = run_path, objects = names(trained_model))
  
  saveRDS(metadata, file = file.path(run_path, "METADATA", paste0("run_metadata_", dsm, ".rds")))
  
  invisible(TRUE)
  }


save_run_metadata <- function(run_path, metadata) {
  saveRDS(metadata, file = file.path(run_path, "METADATA", "config.rds"))
  
  writeLines(capture.output(sessionInfo()), file.path(run_path, "METADATA", "sessionInfo.txt"))
  }

