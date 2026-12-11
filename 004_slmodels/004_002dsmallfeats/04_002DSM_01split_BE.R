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
suppressPackageStartupMessages(library(patchwork))
suppressPackageStartupMessages(library(ggpubr))
suppressPackageStartupMessages(library(cowplot))

### ... Output directories
inputpath <- file.path(path, "004_slmodels", cancer_type)
fullpath <- file.path(inputpath, "02_dsmfeatures/BE")
dir.create(fullpath, recursive = TRUE, showWarnings = FALSE)

### ... Set values
set.seed(200)

### ... Setup summary message
message(sprintf("Running DSM split BE for %s%s", cancer_type, ifelse(useSR, " [SR]", "")))




## 1. Loading data ----
### ... Genes
normexpr_data_all <- 
  fread(sprintf("%s/001_preprocessed_data/%s/Expression/expr_normtpms_primary_%s.tsv",path,cancer_type,cancer_type)) %>%
  dplyr::rename("ENSEMBL" = "V1")

### ... CRGs
hs_crgs <- readRDS(sprintf("%s/002_input_data/crgs_dec22.rds",path))$ENSEMBL

### ... SynLethDB data
sldb_allpairs <- readRDS(sprintf("%s/002_input_data/datafiles/BE/sldb3_classified_pairs_BE.rds",path)) %>% setDT()



## 2. Preparing data ----
### ... 2.1. Labelled pairs ----
### ... All genes with expression
genes <- unique(normexpr_data_all$ENSEMBL)

### ... All potential CRG-gene pairs (full combinatorial space))
allpairs <- CJ(CRG = hs_crgs, Gene2 = genes)
allpairs[, ENSEMBLpair := paste(pmin(CRG, Gene2), pmax(CRG, Gene2), sep = "_")]

### ... All labelled pairs
labelled_pairs <- allpairs[sldb_allpairs[, .(ENSEMBLpair, myclass)] %>% unique(), on = "ENSEMBLpair", nomatch = NULL]

### ... Binary classification: SL vs NON_SL
if (!useSR) {
  labelled_pairs[, myclass := ifelse(myclass %in% c(1,3), 1, 0)]
}


### ... 2.2. Compute positive rate ----
### ... Select all unique genes
all_labgenes <- unique(c(labelled_pairs$CRG, labelled_pairs$Gene2))
genes_dt_base <- data.table(Gene = all_labgenes)
genes_dt_base <- unique(genes_dt_base, by = "Gene")

### ... For each gene, compute in how many pairs it appears and the pairs class, to calculate the positive rate
### ... (p1 = Probability that a randomly selected pair involving this gene is positive)
gene_posirate <- rbind(labelled_pairs[,.(Gene = CRG, myclass)],
                       labelled_pairs[,.(Gene = Gene2, myclass)])[, .(p1 = mean(myclass)), by = Gene]

### ... Classify the genes in bins, based on how likely it is to be in a SL pair
### ...           Low bins:  rarely SL‑involved genes
### ...           High bins: frequent SL hubs
gene_posirate[, class_bin := cut(p1, breaks = c(0,0.1,0.2,0.3,0.5,1), labels = as.character(1:5))]

### ... Keep all genes. If a gene is not present in any SL pair, it's assign to bin 3 to avoid bias (to not penalize rare genes)
genes_dt_base <- merge(genes_dt_base, gene_posirate[,.(Gene,class_bin)], by = "Gene", all.x = TRUE)
genes_dt_base[, class_bin := as.character(class_bin)]
genes_dt_base[is.na(class_bin), class_bin := "3"]
genes_dt_base <- genes_dt_base[,.(class_bin = class_bin[1]), by = Gene] ## One bin per gene



## 3. Running  ----
### ... 3.1. DSM3 optimization ----
###     DSM3 test pairs (both genes unseen) are evenly distributed across folds.
###       - Maximize the minimum fraction of DSM3 pairs per CV
###       - Ensure that each fold has a meaningful DSM3 test set
###       - Avoid empty or tiny DSM3 folds
set.seed(999)
dsm3_opt <- try_many_cvs(labelled_pairs, genes_dt_base, K = 300)

cat("\n=== Best DSM3 proportions ===\n")
print(dsm3_opt$dsm3_stats)

### Classified genes for all CVs
genes_dt <- dsm3_opt$genes_dt
genes_dt <- genes_dt[,.(CV = CV[1], class_bin = class_bin[1]), by = Gene] ## One class+bin per gene


### ... 3.2. DSM2/DSM3 splits ----
dsm23_cvs <- vector("list", 5)

gd <- unique(genes_dt[,.(Gene, CV)], by = "Gene") ## One class per gene
setkey(gd, Gene)

for (i in 1:5) {
  dt <- copy(labelled_pairs)
  
  ### Merge CRG fold
  dt <- merge(dt, gd, by.x = "CRG", by.y = "Gene", all.x = TRUE, allow.cartesian = FALSE)
  setnames(dt, "CV", "CV_crg")
  
  ### Merge Gene2 fold
  dt <- merge(dt, gd, by.x = "Gene2", by.y = "Gene", all.x = TRUE, allow.cartesian = FALSE)
  setnames(dt, "CV", "CV_gene")
  
  ### DSM classification: 
  ### ... DSM3: both genes in the same fold,
  ### ... DSM2: one gene in the evaluated fold,
  ### ... Train: neither gene in the evaluated fold
  dt[, DSMclass := fifelse(CV_crg == i & CV_gene == i, "DSM3",
                           fifelse(CV_crg == i | CV_gene == i, "DSM2", "train"))]
  
  dsm23_cvs[[i]] <- dt[,.(CRG, Gene2, ENSEMBLpair, myclass, DSMclass)]
}


### ... 3.3. DSM1 splits (true 5-fold CV, no overlap) ----
set.seed(12345)
dt_all <- copy(labelled_pairs)

### ... Assign folds separately for pos and neg to keep balance
dt_all[myclass == 1, fold := sample(rep(1:5, length.out = .N))]
dt_all[myclass == 0, fold := sample(rep(1:5, length.out = .N))]

dsm1_list <- vector("list", 5)

for (i in 1:5) {
  dt <- merge(dsm23_cvs[[i]], dt_all[, .(CRG, Gene2, ENSEMBLpair, fold)], 
              by = c("CRG", "Gene2", "ENSEMBLpair"), all.x = TRUE)
  
  dt[, DSM1class := ifelse(fold == i, "DSM1", "train")]
  
  dsm1_list[[i]] <- dt[, !"fold"]
}

### ... 3.4. Combine all splits ----
allDSMsplits <- Reduce(
  function(a, b) merge(a, b, by = c("CRG", "Gene2", "ENSEMBLpair", "myclass"), all = TRUE),
  
  lapply(1:5, function(i) {
    df <- dsm1_list[[i]]
    setnames(df, "DSMclass",  paste0("DSM23_CV", i))
    setnames(df, "DSM1class", paste0("DSM1_CV", i))
    df }) )

cat("\n Pipeline complete: DSM3 optimized, DSM1 5-fold partition.\n")
keep_cols <- colnames(allDSMsplits)
dsmsplits <- allDSMsplits[, ..keep_cols]

## 4. Checking results ----
metrics <- list()

### ... Basic metadata
metrics$info <- list(cancer = cancer_type, useSR = useSR, n_pairs = nrow(allDSMsplits))

### ... ... Fold-wise summaries for DSM2/DSM3 splits
metrics$dsm23 <- lapply(1:5, function(i) {
  col <- paste0("DSM23_CV", i)
  allDSMsplits[, .(n = .N, p1 = mean(myclass)), by = get(col)]
})

### ... Fold-wise summaries for DSM1 split
metrics$dsm1 <- lapply(1:5, function(i) {
  col <- paste0("DSM1_CV", i)
  allDSMsplits[, .(n = .N, p1 = mean(myclass)), by = get(col)]
})


### ... 4.1. DSM3 validation ----
### ... DSM3 constraint: each pair can appear as DSM3 in at most one fold
dsm3_counts <- copy(allDSMsplits)
dsm3_counts[, dsm3_n := rowSums(as.matrix(.SD) == "DSM3"), .SDcols = paste0("DSM23_CV", 1:5)]

metrics$dsm3_summary <- table(dsm3_counts$dsm3_n)
stopifnot(all(dsm3_counts$dsm3_n <= 1))
metrics$dsm3_valid <- TRUE

### ... 4.2. DSM1 validation ----
### ... DSM1 constraint: each pair must appear exactly once in test across CVs
dsm1_counts <- copy(allDSMsplits)
dsm1_counts[, dsm1_n := rowSums(as.matrix(.SD) == "DSM1"), .SDcols = paste0("DSM1_CV", 1:5)]

metrics$dsm1_summary <- table(dsm1_counts$dsm1_n)
stopifnot(all(dsm1_counts$dsm1_n == 1))
metrics$dsm1_valid <- TRUE

### ... 4.3. Console summary ----
cat("\n=== DSM summary ===\n")

cat("\nDSM1 coverage:\n")
print(metrics$dsm1_summary)

cat("\nDSM3 coverage:\n")
print(metrics$dsm3_summary)




sldb_full <- readRDS(sprintf("%s/002_input_data/datafiles/sldb3_classified_pairs.rds", path)) %>% setDT()

labelled_pairs_full <- allpairs[sldb_full[, .(ENSEMBLpair, myclass)] %>% unique(),
                                on = "ENSEMBLpair",
                                nomatch = NULL]

retention_dt <- data.table(Cancer = cancer_type,
                           Pairs_all = uniqueN(labelled_pairs_full$ENSEMBLpair),
                           Pairs_BE = uniqueN(labelled_pairs$ENSEMBLpair))

retention_dt[, RetainedPct := round(100 * Pairs_BE / Pairs_all, 2)]

all_pairs <- unique(labelled_pairs_full$ENSEMBLpair)
be_pairs  <- unique(labelled_pairs$ENSEMBLpair)

overlap_dt <- data.table(Cancer = cancer_type,
                         Pairs_all = length(all_pairs),
                         Pairs_BE = length(be_pairs),
                         Shared = length(intersect(all_pairs, be_pairs)),
                         Lost = length(setdiff(all_pairs, be_pairs)))

overlap_dt[, RetainedPct := round(100 * Shared / Pairs_all, 2)]

compare_dt <- rbindlist(list(labelled_pairs_full[,
                                                 .(Dataset = "All",
                                                   N = .N,
                                                   Positive = sum(myclass %in% c(1,3)),
                                                   Negative = sum(!myclass %in% c(1,3)),
                                                   PosRate = mean(myclass %in% c(1,3)))],
                             labelled_pairs[,
                                            .(Dataset = "BE",
                                              N = .N,
                                              Positive = sum(myclass %in% c(1,3)),
                                              Negative = sum(!myclass %in% c(1,3)),
                                              PosRate = mean(myclass %in% c(1,3)))]))


## 5. Plotting ----
# dsm_palette <- c(DSM1  = "#3F51B5", DSM2  = "#6F86C9", DSM3  = "#232C6B", train = "#EED39A")
# status_levels <- c("DSM1", "DSM2", "DSM3", "train")
# 
# ### ... 5.1. Prepare plotting data ----
# legend_dt <- data.frame(Status = factor(c("DSM1", "DSM2", "DSM3", "train"), levels = c("DSM1", "DSM2", "DSM3", "train")),
#                         x = 1, y = 1)
# 
# ### ... DSM1
# dsm1_base <- rbindlist(lapply(1:5, function(i) {
#   col <- paste0("DSM1_CV", i)
#   tmp <- dsmsplits[, .(Count = .N), by = get(col)]
#   setnames(tmp, "get", "DSM1")
#   tmp[, CV := factor(i)]
#   tmp
# }))
# 
# # Compute proportions and one-line labels
# dsm1_plot_dt <- copy(dsm1_base)
# dsm1_plot_dt[, Fraction := Count / sum(Count), by = CV]
# dsm1_plot_dt[, Percent := sprintf("%.1f%%", 100 * Fraction)]
# dsm1_plot_dt[, Label := paste0(Count, " (", Percent, ")")]
# # dsm1_plot_dt[, Status := factor(DSM1, levels = status_levels)]
# dsm1_plot_dt[, Status := factor(DSM1, levels = c("train", "DSM1"))]
# setorder(dsm1_plot_dt, CV, Status)
# 
# dsm1_plot_dt[, Label := sprintf("%d (%.1f%%)", Count, 100 * Fraction)]
# dsm1_plot_dt[, label_y := cumsum(Fraction) - Fraction / 2, by = CV]
# 
# ### ... DSM2/3
# dsm23_base <- rbindlist(lapply(1:5, function(i) {
#   col <- paste0("DSM23_CV", i)
#   tmp <- dsmsplits[, .(Count = .N), by = get(col)]
#   setnames(tmp, "get", "DSM23")
#   tmp[, CV := factor(i)]
#   tmp
# }))
# 
# dsm_plot_dt <- copy(dsm23_base)
# dsm_plot_dt[, Fraction := Count / sum(Count), by = CV]
# dsm_plot_dt[, Percent := sprintf("%.1f%%", 100 * Fraction)]
# dsm_plot_dt[, Label := paste0(Count, " (", Percent, ")")]
# # dsm_plot_dt[, Status := factor(DSM23, levels = status_levels)]
# dsm_plot_dt[, Status := factor(DSM23, levels = c("train", "DSM3", "DSM2"))]
# setorder(dsm_plot_dt, CV, Status)
# 
# dsm_plot_dt[, Label := sprintf("%d (%.1f%%)", Count, 100 * Fraction)]
# dsm_plot_dt[, label_y := cumsum(Fraction) - Fraction / 2, by = CV]

### ... 5.2. Plotting ALL ----
# shared_fill <- scale_fill_manual(values = dsm_palette, limits = status_levels, breaks = status_levels, drop = FALSE,
#                                  guide = guide_legend(override.aes = list(fill = dsm_palette[status_levels])))
# 
# theme_all_text <- theme(plot.title = element_text(size = 22, face = "bold"),
#                         axis.title = element_text(size = 18),
#                         axis.text = element_text(size = 15),
#                         legend.title = element_text(size = 18),
#                         legend.text  = element_text(size = 15))
# 
# legend_plot <- ggplot(legend_dt, aes(x, y, fill = Status)) +
#   geom_col() +
#   scale_fill_manual(values = dsm_palette) +
#   guides(fill = guide_legend(title = "Data split")) +
#   theme_void() +
#   theme(legend.position = "right",
#         legend.title = element_text(size = 10),
#         legend.text  = element_text(size = 8))
# 
# shared_legend <- get_legend(legend_plot)
# 
# p1 <- ggplot(dsm1_plot_dt, aes(x = CV, y = Fraction, fill = Status)) +
#   geom_bar(stat = "identity", position = position_fill(reverse = TRUE),
#            color = "white", linewidth = 0.2) +
#   shared_fill +
#   theme_minimal() +
#   labs(y = "Proportion", x = "CV", fill = "Data split") +
#   theme(axis.text.y  = element_blank(),
#         axis.ticks.y = element_blank(),
#         axis.title.y = element_blank(),
#         legend.position = "none") +
#   geom_text(data = subset(dsm1_plot_dt, Status != "train"),
#             aes(y = label_y, label = Label),
#             color = "white", size = 5) +
#   geom_text(data = subset(dsm1_plot_dt, Status == "train"),
#             aes(y = label_y, label = Label),
#             color = "black", size = 5)
# 
# p2 <- ggplot(dsm_plot_dt, aes(x = CV, y = Fraction, fill = Status)) +
#   geom_bar(stat = "identity", position = position_fill(reverse = TRUE),
#            color = "white", linewidth = 0.1) +
#   shared_fill +
#   theme_minimal() +
#   labs(y = "Proportion", x = "CV", fill = "Data split") +    
#   theme(axis.text.y  = element_blank(),
#         axis.ticks.y = element_blank(),
#         axis.title.y = element_blank(),
#         legend.position = "none") +
#   geom_text(data = subset(dsm_plot_dt, Status != "train"),
#             aes(y = label_y, label = Label),
#             color = "white", size = 5) +
#   geom_text(data = subset(dsm_plot_dt, Status == "train"),
#             aes(y = label_y, label = Label),
#             color = "black", size = 5)
# 
# p3 <- ((p2/p1) | shared_legend) + plot_layout(widths  = c(8, 1), heights = c(2, 1))
# 
# ### ... 5.3. Plotting DSM1 subsets ----
# # Determine which fold each pair belongs to
# dsm1_assign <- copy(dsm1_counts)
# dsm1_assign[, test_fold :=
#               fifelse(DSM1_CV1 == "DSM1", 1L,
#                       fifelse(DSM1_CV2 == "DSM1", 2L,
#                               fifelse(DSM1_CV3 == "DSM1", 3L,
#                                       fifelse(DSM1_CV4 == "DSM1", 4L,
#                                               fifelse(DSM1_CV5 == "DSM1", 5L, NA_integer_)))))]
# 
# set.seed(1)
# dsm1_assign <- dsm1_assign[order(test_fold)]
# 
# sample_pairs <- rbindlist(lapply(1:5, function(f) {
#   dsm1_assign[test_fold == f][sample(.N, min(100, .N))]
# }))
# 
# plot_dt <- melt(sample_pairs, id.vars = c("CRG", "Gene2"), measure.vars = paste0("DSM1_CV", 1:5),
#                 variable.name = "CV", value.name = "status")
# 
# plot_dt[, status_bin := ifelse(status == "DSM1", "test", "train")]
# plot_dt[, status_bin := factor(status_bin, levels = c("train", "test"))]
# plot_dt[, pair_id := .I, by = .(CRG, Gene2)]
# plot_dt[, CV := factor(CV, levels = paste0("DSM1_CV", 1:5), labels = paste0("CV", 1:5))]
# 
# p_heatmap <- ggplot(plot_dt, aes(x = CV, y = pair_id, fill = status_bin)) +
#   geom_tile() +
#   scale_fill_manual(values = c(test = "#3F51B5", train = "#EED39A"),
#                     name = "Data split", labels = c("Train", "Test")) +
#   theme_minimal() +
#   labs(title = "DSM1 5-fold partition: each pair assigned to exactly one test fold",
#        y = "Pairs", x = "CV")






## 5. Saving data ----
saveRDS(dsmsplits, sprintf("%s/DSMsplits_BE_%s%s.rds",fullpath,includeSR,cancer_type))
saveRDS(metrics, sprintf("%s/DSMmetrics_BE_%s%s.rds", fullpath, includeSR, cancer_type))
saveRDS(retention_dt, sprintf("%s/retention_BE_%s%s.rds", fullpath, includeSR, cancer_type))
saveRDS(overlap_dt, sprintf("%s/overlap_BE_%s%s.rds", fullpath, includeSR, cancer_type))
saveRDS(compare_dt, sprintf("%s/compare_BE_%s%s.rds", fullpath, includeSR, cancer_type))




## 5. Clean environment ----
rm(list = ls())
gc()