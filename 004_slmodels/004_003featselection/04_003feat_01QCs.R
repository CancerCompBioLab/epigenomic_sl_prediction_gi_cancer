## 0. Setup, libraries, functions ----
### ... Paths
path <- here::here()
path_scripts <- file.path(path, "000_scripts/004_slmodels/004_003featselection/")

### ... Functions
source(file.path(path_scripts, "04_000functions_03featselection.R"))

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
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(ggh4x))
suppressPackageStartupMessages(library(ggtext))

### ... Output directories
inputpath <- file.path(path, "004_slmodels", cancer_type, "02_dsmfeatures")
run_path <- build_feature_path(base_path = path, cancer_type = cancer_type, method = "corr_global")

# inputpath <- file.path(path, "004_slmodels", cancer_type)
# fullpath <- file.path(inputpath, "02_dsmfeatures")
# dir.create(fullpath, recursive = TRUE, showWarnings = FALSE)

### ... Set values
source(file.path(path, "000_scripts/004_slmodels/00_colors.R"))
set.seed(200)



features <- c("deaGain", "deaLoss", "deaMet", "deaMut",
              "deaLossMet", "deaMutMet",  "deaMutLoss", "deaMutMetLoss",
              "correlexpr", "ATACseqGI", "ATACseqPANCAN",
              "pathscrgs", "pathsCP", "pathsCPcrgs",
              "pathsKR", "pathsKRcrgs", 
              "pathsKEGG", "pathsKEGGcrgs", "pathsKEGG_MED", "pathsKEGG_MEDcrgs", "pathsREACTOME", "pathsREACTOMEcrgs", 
              "pathsPID", "pathsPIDcrgs", "pathsBIOCARTA", "pathsBIOCARTAcrgs", "pathsWP", "pathsWPcrgs")

feature_labels <- c(deaGain = "Gain", deaLoss = "Loss", deaMet = "Met", deaMut = "Mut",
                    deaLossMet = "Loss+Met", deaMutMet = "Mut+Met", deaMutLoss = "Mut+Loss",
                    deaMutMetLoss = "Mut+Met+Loss", correlexpr = "Co-expression",
                    ATACseqGI = "GI", ATACseqPANCAN = "Pancan",
                    pathscrgs = "CRGs", pathsCP = "CP", pathsCPcrgs = "CP+CRG",
                    pathsKR = "KR", pathsKRcrgs = "KR+CRG",
                    pathsKEGG = "KEGG", pathsKEGGcrgs = "KEGG+CRG",
                    pathsKEGG_MED = "KEGG_MEDICUS", pathsKEGG_MEDcrgs = "KEGG_MEDICUS+CRG",
                    pathsREACTOME = "REACTOME", pathsREACTOMEcrgs = "REACTOME+CRG",
                    pathsPID = "PID", pathsPIDcrgs = "PID+CRG",
                    pathsBIOCARTA = "BIOCARTA", pathsBIOCARTAcrgs = "BIOCARTA+CRG",
                    pathsWP = "WikiPathways", pathsWPcrgs = "WikiPathways+CRG")


# ### ... Setup summary message
# message(sprintf("Running DSM split for %s%s", cancer_type, ifelse(useSR, " [SR]", "")))
# 





## 1. Loading data ----
corr_res <- readRDS(file.path(run_path, paste0("global_corr_features_", includeSR, cancer_type, ".rds")))
dsmfeatlabels <- readRDS(file.path(inputpath, paste0("DSMallfeats_", includeSR, cancer_type, ".rds")))
mutexcombinations <- readRDS(file.path(path, "004_slmodels", "datafiles", "mutex_combinations.rds")) %>% setDT()

mutexcombinations[, ("Var1_omics") := (str_count(Var1_m, "_")+1)]
mutexcombinations[, ("Var2_omics") := (str_count(Var2_m, "_")+1)]
mutexcombinations[, ("Number_omics") := (sprintf("%s-%s",Var1_omics,Var2_omics))]

feature_families <- list(
  DEA = c("deaGain","deaLoss","deaLossMet","deaMet","deaMut","deaMutLoss","deaMutMet","deaMutMetLoss"),
  MUTEX = mutexcombinations$Comparison,
  PATH = c("pathsKR", "pathsCP", "pathscrgs", "pathsCPcrgs", "pathsKRcrgs",
           "pathsKEGG", "pathsKEGG_MED", "pathsREACTOME", "pathsPID", "pathsBIOCARTA", "pathsWP",
           "pathsKEGGcrgs", "pathsKEGG_MEDcrgs", "pathsREACTOMEcrgs", "pathsPIDcrgs",
           "pathsBIOCARTAcrgs", "pathsWPcrgs"),
  ATAC = c("ATACseqGI","ATACseqPANCAN"),
  COEXPR = "correlexpr")

# Family_fill <- c("DEA Single" = DEA_fill, "DEA Multi" = DEA_fill, COEXPR = CORR_fill, ATAC = ATAC_fill, PATHS = PATHS_fill)
family_cols <- c(DEA = DEA, MUTEX = MUTEX, PATH = PATHS, ATAC = ATACfeat, COEXPR = CORR)

feature_family_map <- build_feature_family_map(feature_families)
fam_lookup <- setNames(feature_family_map$family, feature_family_map$feature)



## 2. Violin plots per feature ----
### ... Plot data
plot_dt <- melt(as.data.table(dsmfeatlabels),
                id.vars = c("CRG", "Gene2", "ENSEMBLpair", "myclass"),
                measure.vars = features,
                variable.name = "Feature",
                value.name = "Value")

plot_dt[, Feature := factor(Feature, levels = features)]

plot_dt[, Value_log := log10(Value + 1)]
plot_dt[, pval := wilcox.test(Value ~ myclass)$p.value, by = Feature]

plot_dt[, Family := fifelse(Feature %in% c("deaLossMet", "deaMutMet", "deaMutLoss", "deaMutMetLoss"), "DEA Multi",
                            fifelse(Feature %in% c("deaGain", "deaLoss", "deaMet", "deaMut"), "DEA Single",
                                    fifelse(grepl("^ATAC", Feature), "ATAC", 
                                            fifelse(grepl("^paths", Feature), "PATHS", "COEXPR"))))]

plot_dt[, Family := factor(Family, levels = c("DEA Single", "DEA Multi", "COEXPR", "ATAC", "PATHS"))]


### ... Facet labels colors
strip_df <- data.table(Feature = features)
strip_df[,  Family := fifelse(Feature %in% c("deaLossMet", "deaMutMet", "deaMutLoss", "deaMutMetLoss"), "DEA Multi",
                              fifelse(Feature %in% c("deaGain", "deaLoss", "deaMet", "deaMut"), "DEA Single",
                                      fifelse(grepl("^ATAC", Feature), "ATAC", 
                                              fifelse(grepl("^paths", Feature), "PATHS", "COEXPR"))))]

strip_df[, strip_fill := c("DEA Single" = DEA_fill, "DEA Multi"  = DEA_fill, "COEXPR" = CORR_fill,
                           "ATAC" = ATAC_fill, "PATHS" = PATHS_fill)[Family]]


### ... Significance labels
# pvals <- unique(plot_dt$pval)
sig_tbl <- unique(plot_dt[, .(Feature, pval)])
sig_tbl[, stars := fifelse(pval < 1e-4, "****",
                           fifelse(pval < 1e-3, "***",
                                   fifelse(pval < 1e-2, "**",
                                           fifelse(pval < 5e-2, "*", "ns"))))]

sig_tbl[, label := paste0(stars, "\n", "p = ", signif(pval, 2))]
sig_tbl[, significant := pval < 0.05]
sig_tbl[, Feature := factor(Feature, levels = features)]


### ... Plot
ggplot(plot_dt, aes(x = factor(myclass), y = Value_log, fill = factor(myclass))) +
  # geom_boxplot(width = 0.15, outlier.shape = NA, linewidth = .3) +
  geom_violin(alpha = .7, linewidth = .3) +
  stat_summary(fun = median, geom = "point", size = 1.8, colour = "black") +
  geom_text(data = sig_tbl[significant == FALSE], aes(x = 1.5, y = 2, label = label),
            inherit.aes = FALSE, fontface = "plain", colour = "grey30", size = 2.5) +
  geom_text(data = sig_tbl[significant == TRUE], aes(x = 1.5, y = 2, label = label),
            inherit.aes = FALSE, fontface = "bold", size = 3) +
  # ggpubr::stat_compare_means(aes(label = paste0(after_stat(p.signif), '\n', 'p = ', after_stat(p.format))),
  #                            method = "wilcox.test", bracket.size = 0.4, tip.length = 0.01,
  #                            size = 3, label.y = 2.4, label.x = 1.5) +
  facet_wrap2(~ Feature, ncol = 7, labeller = labeller(Feature = feature_labels),
              strip = strip_themed(background_x = elem_list_rect(fill = strip_df$strip_fill))) + # , colour = "grey60"
  scale_fill_manual(values = c("0" = NON_SL, "1" = SL),
                    labels = c("0" = "NON-SL", "1" = "SL")) +
  scale_x_discrete(labels = c("0" = "NON-SL", "1" = "SL")) +
  coord_cartesian(ylim = c(0, 2.5)) +
  labs(x = NULL, y = "log10(Value + 1)",
       caption =
       "<span style='color:#E2BCCD'>■</span> DEA  |
       <span style='color:#C5E0D0'>■</span> COEXPR  |
       <span style='color:#EACBB1'>■</span> ATAC  |
       <span style='color:#E0D3A7'>■</span> PATHS") +
  # scale_fill_manual(values = c("#A63D57", "#4E79A7")) +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0),
        plot.caption = ggtext::element_markdown(hjust = 0.5, size = 10),
        axis.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold", size = 8, colour = "black"),
        strip.background = element_rect(colour = "grey70"),
        legend.position = "none",
        panel.spacing = unit(0.3, "lines"),
        axis.text = element_text(colour = "black"))



## 3. Correlation analysis results ----
# length(corr_res$selected_features)
# length(corr_res$clusters)

cluster_sizes <- data.table(Cluster = names(corr_res$clusters),
                            Size = lengths(corr_res$clusters))
cluster_sizes[order(-Size)]

cluster_sizes[, Cluster := factor(Cluster, levels = Cluster)]
cluster_dist <- cluster_sizes[, .N, by = Size][order(Size)]

# ggplot(cluster_sizes, aes(Size))+
#   geom_histogram(binwidth = 1, fill = familyspace_col, colour = "white", linewidth = 0.2) +
#   labs(x = "Features per correlation cluster",
#        y = "Number of clusters") +
#   theme_classic(base_size = 13) +
#   theme(axis.title = element_text(face = "bold"),
#         axis.text = element_text(colour = "black"))

ggplot(cluster_dist, aes(Size, N)) +
  geom_col(fill = search_col, colour = "white", linewidth = 0.3, width = 0.85) +
  geom_text(aes(label = N), vjust = -0.3, fontface = "bold", size = 3.5) +
  scale_x_continuous(breaks = cluster_dist$Size) +
  coord_cartesian(ylim = c(0, 150)) +
  expand_limits(y = max(cluster_dist$N) * 1.1) +
  theme_classic(base_size = 13) +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        plot.caption = element_text(hjust = 1, size = 9)) +
  labs(x = "Features per correlation cluster", y = "Number of clusters",
       caption = paste0("Correlation threshold = ", corr_res$cor_cutoff))
  
# 
# ggplot(cluster_dist, aes(Size, cumsum(N) / sum(N))) +
#   geom_line(linewidth = 1.2, colour = familyspace_col) +
#   geom_point(size = 2, colour = familyspace_col) +
#   scale_y_continuous(labels = scales::percent) +
#   labs(x = "Features per correlation cluster",
#        y = "Cumulative fraction of clusters") +
#   theme_classic(base_size = 13)




cluster_tbl <- rbindlist(lapply(names(corr_res$clusters), function(cl){
  data.table(Cluster = cl,
             Feature = corr_res$clusters[[cl]],
             Selected = corr_res$clusters[[cl]] %in% corr_res$selected_features)
  })
  )

cluster_tbl[, Cluster := factor(Cluster, levels = cluster_sizes[order(-Size)]$Cluster)]
cluster_tbl[, Size := .N, by = Cluster]
cluster_tbl[, Family := fam_lookup[Feature]]


family_summary <- cluster_tbl[, .(Original = .N, Selected = sum(Selected)), by = Family]
family_summary[, Removed := Original - Selected]
family_summary[, PctSelected := 100 * Selected / Original]

family_notmutex <- family_summary[Family != "MUTEX"]
family_notmutex[, Family := factor(Family, levels = c("COEXPR", "ATAC", "DEA", "PATH"))]


p_nomutex <- ggplot(family_notmutex, aes(x = reorder(Family, Original))) +
  geom_col(aes(y = Original), fill = feat_fill_cols[family_notmutex$Family], width = .75) +
  geom_col(aes(y = Selected), fill = feat_main_cols[family_notmutex$Family], colour = "white", linewidth = 0.2, width = .75) +
  geom_text(aes(y = Original + 0.8, label = sprintf("%d/%d\n%.0f%%", Selected, Original, PctSelected)),
            fontface = "bold", size = 4) +
  labs(x = NULL, y = "Features") +
  coord_cartesian(ylim = c(0, 20)) +
  theme_classic(base_size = 13) +
  theme(legend.position = "none",
        axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        plot.caption = element_text(hjust = 0.5, size = 10)) +
  labs(caption =
  "Light bars indicate original features; dark bars indicate representative features retained after correlation filtering.")


family_mutex <- family_summary[Family == "MUTEX"]

p_mutex <- ggplot(family_mutex, aes(x = Family)) +
  geom_col(aes(y = Original), fill = feat_fill_cols[family_mutex$Family], width = .75) +
  geom_col(aes(y = Selected), fill = feat_main_cols[family_mutex$Family], colour = "white", linewidth = 0.2, width = .75) +
  geom_text(aes(y = Original + 30, label = sprintf("%d/%d\n%.0f%%", Selected, Original, PctSelected)),
            fontface = "bold", size = 4) +
  labs(x = NULL, y = "Features") +
  coord_cartesian(ylim = c(0, 800)) +
  theme_classic(base_size = 13) +
  theme(legend.position = "none",
        axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black")) 



(p_nomutex | p_mutex) +
  plot_layout(widths = c(4, 1)) 



