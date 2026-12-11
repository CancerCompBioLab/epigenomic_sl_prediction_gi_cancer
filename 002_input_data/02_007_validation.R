## 0. Setup, libraries, functions ----
### ... Paths
# path <- here::here()
path <- here::here()
path_scripts <- file.path(path, "000_scripts/002_input_data/")

### ... Functions
source(file.path(path_scripts, "02_000functions_0plots.R"))

### ... Input arguments
args <- commandArgs(trailingOnly = TRUE)
params <- parse_args(args, required = c("cancer"))

cancer_type <- params$cancer

### ... Libraries
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(rstatix))
suppressPackageStartupMessages(library(grid))
suppressPackageStartupMessages(library(ggrastr))
suppressPackageStartupMessages(library(ggpubr))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(EnvStats))
suppressPackageStartupMessages(library(viridis))

### ... Creating specific directory
prepr_expr_path <- file.path(path, "001_preprocessed_data", cancer_type, "Expression")
input_expr_path <- file.path(path, "002_input_data", cancer_type, "Expression")
prepr_cnv_path <- file.path(path, "001_preprocessed_data", cancer_type, "CNV")
plot_dir <- file.path(path, "002_input_data", cancer_type, "Expression", "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

### ... Set values
source(file.path(path, "000_scripts/004_slmodels/00_colors.R"))

VOLCANO_EXPR <- list(pos = unname(expr_cols["over"]), neg = unname(expr_cols["under"]))
VOLCANO_CNV <- list(pos = unname(cnv_cols["gain"]), neg = unname(cnv_cols["loss"]))
VOLCANO_TN <- list(pos = unname(sample_cols["tumor"]), neg = unname(sample_cols["normal"]))





## 1. Loading data ----
### ... Primary and Normal samples raw, TPM counts 
rawcounts_primary <- read_expr_matrix(file.path(prepr_expr_path, sprintf("expr_rawcounts_primary_%s.tsv", cancer_type)))
rawcounts_normal <- read_expr_matrix(file.path(prepr_expr_path, sprintf("expr_rawcounts_normal_%s.tsv", cancer_type)))
tpms_primary <- read_expr_matrix(file.path(prepr_expr_path, sprintf("expr_normtpms_primary_%s.tsv", cancer_type)))

### ... Over- and Under-expression
over_cases <- read_expr_matrix(file.path(input_expr_path, sprintf("exp_input_over_%s.tsv", cancer_type)))
under_cases <- read_expr_matrix(file.path(input_expr_path, sprintf("exp_input_under_%s.tsv", cancer_type)))

### ... CNV classification
cnv_classif <- read_expr_matrix(file.path(prepr_cnv_path,
                                          sprintf("cnv_total_copy_number_classification_%s.tsv", cancer_type)))



## 2. Preparing data ----
tpms_long  <- to_long(tpms_primary, "expr")
over_long  <- to_long(over_cases, "over")
under_long <- to_long(under_cases, "under")
cnv_long   <- to_long(cnv_classif, "CNV")

### ... 2.1. Over-/Under-expression ----
cases_overunder <- over_long %>% left_join(under_long, by = c("ENSEMBL", "Sample")) %>%
  left_join(tpms_long, by = c("ENSEMBL", "Sample")) %>%
  mutate(overunder = case_when(over == 1  ~  1,
                               under == 1 ~ -1,
                               TRUE       ~  0))

over_expr <- make_expr_matrix(cases_overunder, over == 1)
under_expr <- make_expr_matrix(cases_overunder, under == 1)
base_expr <- make_expr_matrix(cases_overunder, overunder != 1)

cases_overunder$overunder <- factor(cases_overunder$overunder,
                                    levels = c(-1,0,1),
                                    labels = c("Under","Baseline","Over"))

expr_n <- cases_overunder %>% distinct(ENSEMBL, Sample, overunder) %>% dplyr::count(overunder) %>%
  arrange(match(overunder, c("Under","Baseline","Over")))

### ... 2.2. Gain/Loss ----
cases_cnv <- cnv_long %>% left_join(tpms_long, by = c("ENSEMBL", "Sample")) %>%
  mutate(across(where(is.character), trimws))

gain_expr <- make_expr_matrix(cases_cnv, CNV == 1)
loss_expr <- make_expr_matrix(cases_cnv, CNV == -1)
diploid_expr <- make_expr_matrix(cases_cnv, CNV == 0)

cases_cnv$CNV <- factor(cases_cnv$CNV,
                        levels = c(-1,0,1),
                        labels = c("Loss","Diploid","Gain"))

cnv_n <- cases_cnv %>% distinct(ENSEMBL, Sample, CNV) %>% dplyr::count(CNV) %>%
  arrange(match(CNV, c("Loss","Diploid","Gain")))



## 3. Running analysis ----
has_normal_samples <- (ncol(rawcounts_normal) - 1) >= 8

# if (has_normal_samples) {
#   dea_primarynormal <- deaexpr_wcoxtest(rawcounts_normal, rawcounts_primary, method = "raw")
#   }
# 
# ### ... Expression classes
# cat("Running overexpression DEA\n")
# dea_overexpr  <- deaexpr_wcoxtest(base_expr, over_expr)
# 
# cat("Running underexpression DEA\n")
# dea_underexpr <- deaexpr_wcoxtest(base_expr, under_expr)
# 
# cat("Combining over/underexpression DEA\n")
# dea_overunder <- bind_rows(dea_overexpr  %>% mutate(comp = "Over"),
#                            dea_underexpr %>% mutate(comp = "Under"))
# 
# 
# ### ... CNV classes
# cat("Running gain DEA\n")
# dea_gain <- deaexpr_wcoxtest(diploid_expr, gain_expr)
# 
# cat("Running loss DEA\n")
# dea_loss <- deaexpr_wcoxtest(diploid_expr, loss_expr)
# 
# cat("Combining gain/loss DEA\n")
# dea_gainloss <- bind_rows(dea_gain %>% mutate(comp = "Gain"),
#                           dea_loss %>% mutate(comp = "Loss"))
# 
# ### ... Save DEA results
# dea_results <- list(overexpr = dea_overexpr, underexpr = dea_underexpr, overunder = dea_overunder,
#                     gain = dea_gain, loss = dea_loss, gainloss = dea_gainloss)
# 
# if (has_normal_samples) {
#   dea_results$primarynormal <- dea_primarynormal
#   }
# 
# saveRDS(dea_results, file.path(plot_dir, sprintf("dea_results_%s.rds", cancer_type)))


### ... Statistics for boxplots
df_wilcox <- get_pairwise_stats(cases_overunder, "overunder") %>% setDT()
df_wilcox_cnv <- get_pairwise_stats(cases_cnv, "CNV") %>% setDT()

### ... Save Pairwiset results
validation_stats <- list(expr = df_wilcox, cnv = df_wilcox_cnv)
saveRDS(validation_stats, file.path(plot_dir, sprintf("validation_stats_%s.rds", cancer_type)))

validation_data <- list(cases_overunder = cases_overunder, cases_cnv = cases_cnv,
                        expr_n = expr_n, cnv_n = cnv_n)

saveRDS(validation_data, file.path(plot_dir, sprintf("validation_data_%s.rds", cancer_type)))



under_med <- median(as.numeric(cases_overunder$expr[cases_overunder$overunder == "Under"]), na.rm = TRUE)
baseline_med <- median(as.numeric(cases_overunder$expr[cases_overunder$overunder == "Baseline"]), na.rm = TRUE)
over_med <- median(as.numeric(cases_overunder$expr[cases_overunder$overunder == "Over"]), na.rm = TRUE)
loss_med <- median(as.numeric(cases_cnv$expr[cases_cnv$CNV == "Loss"]), na.rm = TRUE)
diploid_med <- median(as.numeric(cases_cnv$expr[cases_cnv$CNV == "Diploid"]), na.rm = TRUE)
gain_med <- median(as.numeric(cases_cnv$expr[cases_cnv$CNV == "Gain"]), na.rm = TRUE)

validation_summary <- data.table(
  CancerType = cancer_type,
  Comparison = c("Under vs Baseline", "Baseline vs Over", "Loss vs Diploid", "Diploid vs Gain"),
  Family = c("Expression", "Expression", "CNV", "CNV"),
  Effect = c(under_med - baseline_med,
             over_med - baseline_med,
             loss_med - diploid_med,
             gain_med - diploid_med),
  P = c(df_wilcox[group1 == "Under" & group2 == "Baseline", p.adj],
        df_wilcox[group1 == "Baseline" & group2 == "Over", p.adj],
        df_wilcox_cnv[group1 == "Loss" & group2 == "Diploid", p.adj],
        df_wilcox_cnv[group1 == "Diploid" & group2 == "Gain", p.adj]),
  Signif = c(df_wilcox[group1 == "Under" & group2 == "Baseline", p.adj.signif],
             df_wilcox[group1 == "Baseline" & group2 == "Over", p.adj.signif],
             df_wilcox_cnv[group1 == "Loss" & group2 == "Diploid", p.adj.signif],
             df_wilcox_cnv[group1 == "Diploid" & group2 == "Gain", p.adj.signif]))

saveRDS(validation_summary, file.path(plot_dir, sprintf("validation_summary_%s.rds", cancer_type)))

## 4. Plotting data ----
# dea_results <- readRDS(file.path(plot_dir, sprintf("dea_results_%s.rds", cancer_type)))
# validation_stats <- readRDS(file.path(plot_dir, sprintf("validation_stats_%s.rds", cancer_type)))
# 
# dea_overexpr  <- dea_results$overexpr
# dea_underexpr <- dea_results$underexpr
# dea_overunder <- dea_results$overunder
# 
# dea_gain      <- dea_results$gain
# dea_loss      <- dea_results$loss
# dea_gainloss  <- dea_results$gainloss
# 
# if (has_normal_samples && "primarynormal" %in% names(dea_results)) {
#   dea_primarynormal <- dea_results$primarynormal
# }
# 
# dea_overunder <- bind_rows(
#   dea_overexpr %>% mutate(comp = sprintf("Over\n(n=%s vs n=%s)", Nsamples_event[1], Nsamples_wt[1])),
#   dea_underexpr %>% mutate(comp = sprintf("Under\n(n=%s vs n=%s)", Nsamples_event[1], Nsamples_wt[1])))
# 
# dea_gainloss <- bind_rows(
#   dea_gain %>% mutate(comp = sprintf("Gain\n(n=%s vs n=%s)", Nsamples_event[1], Nsamples_wt[1])),
#   dea_loss %>% mutate(comp = sprintf("Loss\n(n=%s vs n=%s)", Nsamples_event[1], Nsamples_wt[1])))
# 
# df_wilcox <- validation_stats$expr
# df_wilcox_cnv <- validation_stats$cnv
# 
# 
# ### ... 4.1. Volcano plots ----
# if (has_normal_samples) {
#   vp_primary_normal <- volcanoplot(dea_primarynormal, ptitle = "Tumor vs Normal",
#                                    color1 = VOLCANO_TN$pos, color2 = VOLCANO_TN$neg)
#   } else {
#     vp_primary_normal <- NULL
#     }
# 
# vp_over <- volcanoplot(dea_overexpr, color1 = VOLCANO_EXPR$pos, color2 = VOLCANO_EXPR$neg,
#                        ptitle = sprintf("Overexpression vs Baseline\n(n=%s vs n=%s)",
#                                         dea_overexpr$Nsamples_event[1], dea_overexpr$Nsamples_wt[1]))
# 
# vp_under <- volcanoplot(dea_underexpr, color1 = VOLCANO_EXPR$pos, color2 = VOLCANO_EXPR$neg,
#                         ptitle = sprintf("Underexpression vs Baseline\n(n=%s vs n=%s)",
#                                          dea_underexpr$Nsamples_event[1], dea_underexpr$Nsamples_wt[1]))
# 
# vpoverunder <- volcanoplot(dea_overunder, color1 = VOLCANO_EXPR$pos, color2 = VOLCANO_EXPR$neg,
#                            facet = "yes")
# 
# 
# vp_gain <- volcanoplot(dea_gain, color1 = VOLCANO_CNV$pos, color2 = VOLCANO_CNV$neg,
#                        ptitle = sprintf("Gain vs Diploid\n(n=%s vs n=%s)",
#                                         dea_gain$Nsamples_event[1], dea_gain$Nsamples_wt[1]))
# 
# vp_loss <- volcanoplot(dea_loss, color1 = VOLCANO_CNV$pos, color2 = VOLCANO_CNV$neg,
#                        ptitle = sprintf("Loss vs Diploid\n(n=%s vs n=%s)",
#                                         dea_loss$Nsamples_event[1], dea_loss$Nsamples_wt[1]))
# 
# vpgainloss <- volcanoplot(dea_gainloss, facet = "yes", color1 = VOLCANO_CNV$pos, color2 = VOLCANO_CNV$neg)
# 
# 
# ### ... 4.2. Boxplots ----
# ### ... Over-/Under-expression
# bp_ouexpr <- ggplot(cases_overunder %>% mutate(expr = as.numeric(expr)), aes(overunder, expr, fill = overunder)) +
#   geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.8) +
#   stat_summary(fun = median, geom = "point", colour = "black", size = 1.8) +
#   stat_pvalue_manual(df_wilcox %>% filter(group1 == "Baseline" | group2 == "Baseline"), label = "plot.pval", size = 3) +
#   scale_fill_manual(values = c("Under" = expr_cols[["under"]],
#                                "Baseline" = expr_cols[["baseline"]],
#                                "Over" = expr_cols[["over"]]),
#                     labels = c("Under", "Baseline", "Over")) +
#   scale_x_discrete(labels = c("Under" = paste0("Under\nn=", expr_n$n[1]),
#                               "Baseline"  = paste0("Baseline\nn=", expr_n$n[2]),
#                               "Over"  = paste0("Over\nn=", expr_n$n[3]))) +
#   labs(x = NULL, y = "Normalized expression", fill = "Expression class") +
#   theme_classic(base_size = 12) +
#   theme(legend.position = "none")
# 
# 
# 
# ### ... CNV
# bp_cnv <- ggplot(cases_cnv %>% mutate(expr = as.numeric(expr)) %>% filter(is.finite(expr), !is.na(CNV)),
#                  aes(CNV, expr, fill = CNV)) +
#   geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.8) +
#   stat_summary(fun = median, geom = "point", colour = "black", size = 1.8) +
#   stat_pvalue_manual(df_wilcox_cnv %>% filter(group1 == "Diploid" | group2 == "Diploid"), label = "plot.pval", size = 3) +
#   scale_fill_manual(values = c("Loss" = cnv_cols[["loss"]],
#                                "Diploid" = cnv_cols[["diploid"]],
#                                "Gain" = cnv_cols[["gain"]]),
#                     labels = c("Loss", "Diploid", "Gain")) +
#   scale_x_discrete(labels = c("Loss" = paste0("Loss\nn=", cnv_n$n[1]),
#                               "Diploid"  = paste0("Diploid\nn=", cnv_n$n[2]),
#                               "Gain"  = paste0("Gain\nn=", cnv_n$n[3]))) +
#   labs(x = NULL, y = "Normalized expression", fill = "CNV state") +
#   theme_classic(base_size = 12) +
#   theme(legend.position = "none")
# 
# 
# plot_list <- list(vp_over = vp_over, vp_under = vp_under, vpoverunder = vpoverunder,
#                   vp_gain = vp_gain, vp_loss = vp_loss, vpgainloss = vpgainloss,
#                   bp_ouexpr = bp_ouexpr, bp_cnv = bp_cnv)
# 
# if (has_normal_samples) {
#   plot_list <- c(list(vp_primary_normal = vp_primary_normal), plot_list)
#   }
# 
# # saveRDS(plot_list, file.path(plot_dir, sprintf("expression_plots_%s.rds", cancer_type)))
# # purrr::iwalk(plot_list, ~ save_png(.x, file.path(plot_dir, sprintf("%s_%s.png", .y, cancer_type))))
# 
# purrr::iwalk(plot_list, function(p, nm){
# 
#   outfile <- file.path(plot_dir, sprintf("clean_%s_%s.png", nm, cancer_type))
# 
#   cat("Saving:", outfile, "\n")
# 
#   tryCatch({
#     save_png(p, outfile)
#     cat("OK:", outfile, "\n")
#     }, error = function(e){
#       cat("FAILED:", nm, "\n")
#       print(e)
#       })
#   })
# 
# # For web display or presentations: width and height in pixels (e.g., 800x600, 1200x900), res around 72-150 dpi.
# # For high-quality printing or publications: width and height in inches, with a res around 300-600 dpi.
# ### units = "in", width = 4, height = 4, res = 600)


