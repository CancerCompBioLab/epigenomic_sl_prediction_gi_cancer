## 0. Setup, libraries, functions ----
### ... Paths
path <- here::here()
path_scripts <- file.path(path, "000_scripts/004_slmodels/004_003featselection/")

### ... Functions
source(file.path(path_scripts, "04_000functions_03featselection.R"))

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

### ... Set values
source(file.path(path, "000_scripts/004_slmodels/00_colors.R"))
set.seed(200)





## 1. Loading data ----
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

hnsc <- "HNSC"
esca_ad <- "ESCA_AC"
esca_sq <- "ESCA_SCC"
stad <- "STAD"
lihc <- "LIHC"
chol <- "CHOL"
paad <- "PAAD"
coad <- "COAD"
read <- "READ"
coadread <- "COADREAD"

allGI <- c(hnsc, esca_ad, esca_sq, stad, lihc, chol, paad, coad, read, coadread) # 


dsmfeatlabels <- list()

for (gi in allGI) {
  
  inputpath <- file.path(path, "004_slmodels", gi, "02_dsmfeatures")
  dsmfeatlabels[[gi]] <- readRDS(file.path(inputpath, paste0("DSMallfeats_", includeSR, gi, ".rds")))
 
  }


summary_dt <- rbindlist(
  lapply(names(dsmfeatlabels), function(cancer){

    dt <- as.data.table(dsmfeatlabels[[cancer]])

    melt_dt <- melt(dt,
                    id.vars = c("myclass"),
                    measure.vars = features,
                    variable.name = "Feature",
                    value.name = "Value")

    melt_dt[, .(Median_SL = median(Value[myclass == 1], na.rm = TRUE),
                Median_NONSL = median(Value[myclass == 0], na.rm = TRUE),
                Effect = median(Value[myclass == 1], na.rm = TRUE) - median(Value[myclass == 0], na.rm = TRUE),
                Pvalue = wilcox.test(Value ~ myclass)$p.value), by = Feature][, Cancer := cancer]
    }), fill = TRUE
  )

summary_dt[, WilcoxScore := (-log10(Pvalue))]
summary_dt[, HeatmapScore := log10(WilcoxScore + 1)]

summary_dt[, Signif :=
             fifelse(Pvalue < 1e-4, "****",
                     fifelse(Pvalue < 1e-3, "***",
                             fifelse(Pvalue < 1e-2, "**",
                                     fifelse(Pvalue < 5e-2, "*", ""))))]

summary_dt[, Feature := factor(Feature, levels = features)]
summary_dt[, Cancer := factor(Cancer, levels = allGI)]
summary_dt[, Family := fifelse(grepl("^dea", Feature), "DEA",
                               fifelse(grepl("^ATAC", Feature), "ATAC",
                                       fifelse(grepl("^paths", Feature), "PATHS",
                                               "COEXPR")))]

summary_dt[, Family := factor(Family, levels = c("DEA", "COEXPR", "ATAC", "PATHS"))]


# 
# ggplot(summary_dt, aes(x = Cancer, y = Feature, fill = Effect)) +
#   geom_tile() +
#   geom_text(aes(label = Signif)) +
#   scale_fill_gradient2(low = NON_SL, mid = "white", high = SL, midpoint = 0)
# 
# summary(summary_dt$WilcoxScore)
# 
# quantile(
#   summary_dt$WilcoxScore,
#   probs = c(0,.25,.5,.75,.9,.95,.99),
#   na.rm = TRUE
# )

# 
# family_bar <- unique(summary_dt[, .(Feature, Family)])
# family_bar[, x := "Family"]


ggplot(summary_dt, aes(x = Cancer, y = Feature, fill = HeatmapScore)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  facet_grid2(Family ~ ., scales = "free_y", space = "free_y", switch = "y",
              strip = ggh4x::strip_themed(
                background_y = elem_list_rect(fill = c(DEA_fill, CORR_fill, ATAC_fill, PATHS_fill)))) +
  # geom_text(data = summary_dt[Pvalue >= 0.05], aes(label = Signif), colour = "grey70", size = 2.5) +
  geom_text(data = summary_dt[Pvalue < 0.05], aes(label = Signif), fontface = "bold", colour = "black", size = 3) +
  # geom_hline(yintercept = c(4.5, 8.5, 9.5, 11.5), colour = "white", linewidth = 1) +
  scale_y_discrete(labels = feature_labels) +
  scale_fill_viridis_c(option = "magma", na.value = "grey70", begin = 0.15) +
  labs(fill = "Wilcoxon\nsignificance",
       # subtitle = "Higher intensity indicates stronger SL vs NON-SL separation",
       caption =
       "Wilcoxon rank-sum tests comparing SL and NON-SL pairs (log10(-log10(PValue)+1)).
       * p<0.05; ** p<0.01; *** p<0.001; **** p<0.0001") +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0),
        axis.title = element_text(face = "bold"),
        axis.text.x = element_text(angle = 0), #, hjust = 1
        axis.text.y = element_text(size = 9),
        strip.placement = "outside",
        strip.text = element_text(face = "bold", size = 10, colour = "black"),
        strip.switch.pad.wrap = unit(2, "mm"),
        strip.text.y.left = element_text(angle = 0, face = "bold"),
        plot.caption = element_text(size = 8, hjust = 1),
        strip.background = element_rect(colour = "grey70"),
        panel.grid = element_blank())

# summary_dt <- rbindlist(
#   lapply(names(dsmfeatlabels), function(cancer){
#     
#     dt <- as.data.table(dsmfeatlabels[[cancer]])
#     
#     melt_dt <- melt(dt, 
#                     id.vars = "myclass",
#                     measure.vars = features,
#                     variable.name = "Feature",
#                     value.name = "Value")
#     
#     melt_dt[,
#             { ## Sample sizes
#               n_sl    <- sum(myclass == 1)
#               n_nonsl <- sum(myclass == 0)
#               
#               ## Wilcoxon test
#               wt <- wilcox.test(Value ~ myclass)
#               
#               ## Wilcoxon U statistic
#               u_stat <- as.numeric(wt$statistic) - n_sl * (n_sl + 1) / 2
#               
#               ## AUC: probability that a random SL pair
#               ## scores higher than a random NON-SL pair
#               auc <- u_stat / (n_sl * n_nonsl)
#               
#               ## Center around 0 for heatmap visualization
#               effect <- auc - 0.5
#               
#               .(Median_SL    = median(Value[myclass == 1], na.rm = TRUE),
#                 Median_NONSL = median(Value[myclass == 0], na.rm = TRUE),
#                 AUC          = auc,
#                 Effect       = effect,
#                 Pvalue       = wt$p.value)
#               }, by = Feature][, Cancer := cancer]
#     }), fill = TRUE
#   )

# summary_dt[, Score := sign(Effect) * (-log10(Pvalue))]



# ggplot(summary_dt, aes(x = Cancer, y = Feature, fill = Value_log)) +
#   geom_tile() +
#   geom_text(aes(label = Signif)) +
#   scale_fill_viridis_c(
#     option = "magma"
#   )


ggplot(summary_dt, aes(x = Cancer, y = Feature, fill = Score_plot)) +
  geom_tile() +
  geom_text(aes(label = Signif)) +
  scale_fill_gradient(
    low = "white",
    high = DEA
  )

  scale_fill_gradient2(low = NON_SL, mid = "white", high = SL, midpoint = 0)





feature_summary <- summary_dt[, .(MeanEffect = mean(Effect),
                                  Nsigs = sum(Pvalue < 0.05)), by = Feature]

ggplot(feature_summary, aes(reorder(Feature, Nsigs), Nsigs)) +
  geom_col()



feature_labels <- c(deaGain = "DEA Gain", deaLoss = "DEA Loss", deaMet = "DEA Met", deaMut = "DEA Mut",
                    deaLossMet = "DEA Loss+Met", deaMutMet = "DEA Mut+Met", deaMutLoss = "DEA Mut+Loss",
                    deaMutMetLoss = "DEA Mut+Met+Loss", correlexpr    = "Co-expression",
                    ATACseqGI = "ATAC GI", ATACseqPANCAN = "ATAC Pancan",
                    pathscrgs = "PATHS CRGs", pathsCP = "PATHS CP", pathsCPcrgs = "PATHS CP+CRG",
                    pathsKR = "PATHS KR", pathsKRcrgs = "PATHS KR+CRG",
                    pathsKEGG = "PATHS KEGG", pathsKEGGcrgs = "PATHS KEGG+CRG",
                    pathsKEGG_MED = "PATHS KEGG_MEDICUS", pathsKEGG_MEDcrgs = "PATHS KEGG_MEDICUS+CRG",
                    pathsREACTOME = "PATHS REACTOME", pathsREACTOMEcrgs = "PATHS REACTOME+CRG",
                    pathsPID = "PATHS PID", pathsPIDcrgs = "PATHS PID+CRG",
                    pathsBIOCARTA = "PATHS BIOCARTA", pathsBIOCARTAcrgs = "PATHS BIOCARTA+CRG",
                    pathsWP = "PATHS WikiPathways", pathsWPcrgs = "PATHS WikiPathways+CRG")

plot_dt <- melt(as.data.table(dsmfeatlabels),
                id.vars = c("CRG", "Gene2", "ENSEMBLpair", "myclass"),
                measure.vars = features,
                variable.name = "Feature",
                value.name = "Value")

plot_dt[, Value_log := log10(Value + 1)]
plot_dt[, FeatureGroup := fifelse(grepl("^dea", Feature), "DEA",
                                  fifelse(grepl("^ATAC", Feature), "ATAC",
                                          fifelse(grepl("^paths", Feature), "PATHS", "COEXPR")))]

plot_dt[Feature %in% c("deaGain", "deaLoss", "deaMet", "deaMut"), FeatureGroup := "DEA Single"]
plot_dt[Feature %in% c("deaLossMet", "deaMutMet", "deaMutLoss", "deaMutMetLoss"), FeatureGroup := "DEA Multi"]
plot_dt[, Feature := factor(Feature, levels = features)]

plot_dt[, FeatureGroup := factor(FeatureGroup, levels = c("DEA Single", "DEA Multi", "CORR", "ATAC", "PATHS"))]
plot_dt[, pval := wilcox.test(Value ~ myclass)$p.value, by = Feature]
pvals <- unique(plot_dt$pval)

strip_df <- unique(plot_dt[, .(Feature, FeatureGroup)])
strip_df <- strip_df[match(levels(plot_dt$Feature), Feature)]
strip_df[, strip_fill := c("DEA Single" = DEA_fill, "DEA Multi" = DEA_fill,
                           ATAC = ATAC_fill, PATHS = PATHS_fill, COEXPR  = CORR_fill)[FeatureGroup]]
FeatureGroup_fill <- c("DEA Single" = DEA_fill, "DEA Multi" = DEA_fill, COEXPR = CORR_fill, ATAC = ATAC_fill, PATHS = PATHS_fill)

sig_tbl <- unique(plot_dt[, .(Feature, pval)])
sig_tbl[, stars := fifelse(pval < 1e-4, "****",
                           fifelse(pval < 1e-3, "***",
                                   fifelse(pval < 1e-2, "**",
                                           fifelse(pval < 5e-2, "*", "ns"))))]

sig_tbl[, label := paste0(stars, "\n", "p = ", signif(pval, 2))]
sig_tbl[, significant := pval < 0.05]
sig_tbl[, Feature := factor(Feature, levels = features)]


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
              strip = strip_themed(background_x = elem_list_rect(fill = strip_df$strip_fill, colour = "grey60"))) +
  scale_fill_manual(values = c("0" = NON_SL, "1" = SL),
                    labels = c("0" = "NON-SL", "1" = "SL")) +
  scale_x_discrete(labels = c("0" = "NON-SL", "1" = "SL")) +
  coord_cartesian(ylim = c(0, 2.5)) +
  labs(x = NULL, y = "log10(Value + 1)") +
  # scale_fill_manual(values = c("#A63D57", "#4E79A7")) +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0),
        axis.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold", size = 8, colour = "black"),
        strip.background = element_rect(colour = "grey70"),
        legend.position = "none",
        panel.spacing = unit(0.3, "lines"),
        axis.text = element_text(colour = "black"))










