## 0. SETUP, LIBRARIES, FUNCTIONS ----
### PATHS ----------
path <- here::here()

fig_data_dir <- file.path(path)
fig_out_dir  <- file.path(path, "figure_files")

dir.create(fig_out_dir, recursive = TRUE, showWarnings = FALSE)


source("00_colors.R")

save_plot <- function(plot_obj, name, width = 12, height = 8, dpi = 300,
                      outdir = fig_out_dir) {
  
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  ggsave(filename = file.path(outdir, paste0(name, ".png")),
         plot = plot_obj,
         width = width,
         height = height,
         dpi = dpi)
  
  ggsave(filename = file.path(outdir, paste0(name, ".pdf")),
         plot = plot_obj,
         width = width,
         height = height)
}

theme_sl <- function() {
  
  theme_classic(base_size = 13) +
    theme(plot.title = element_text(size = 20, face = "bold", hjust = 0),
          plot.subtitle = element_text(size = 18, colour = "grey30"),
          axis.title = element_text(face = "bold"),
          axis.text = element_text(colour = "black"),
          panel.grid.minor = element_blank(),
          legend.position = "top",
          legend.title = element_text(face = "bold"),
          strip.text = element_text(face = "bold", size = 12))
}

theme_set(theme_sl())

### LIBRARIES ----------
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(knitr))
suppressPackageStartupMessages(library(reactable))
suppressPackageStartupMessages(library(DT))
suppressPackageStartupMessages(library(htmltools))
suppressPackageStartupMessages(library(stringr))

suppressPackageStartupMessages(library(SummarizedExperiment))
suppressPackageStartupMessages(library(MatrixGenerics))
suppressPackageStartupMessages(library(matrixStats))
suppressPackageStartupMessages(library(GenomicRanges))
suppressPackageStartupMessages(library(stats4))
suppressPackageStartupMessages(library(BiocGenerics))

suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(ggpubr))
suppressPackageStartupMessages(library(viridis))
suppressPackageStartupMessages(library(ggsankey))
suppressPackageStartupMessages(library(scales))
suppressPackageStartupMessages(library(patchwork))
suppressPackageStartupMessages(library(gt))


suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(ranger))
suppressPackageStartupMessages(library(foreach))
suppressPackageStartupMessages(library(doParallel))
suppressPackageStartupMessages(library(mlr3))
suppressPackageStartupMessages(library(mlr3verse))
suppressPackageStartupMessages(library(caret))

suppressPackageStartupMessages(library(pROC))
suppressPackageStartupMessages(library(PRROC))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
suppressPackageStartupMessages(library(ggpubr))
suppressPackageStartupMessages(library(ComplexHeatmap))
suppressPackageStartupMessages(library(circlize))
suppressPackageStartupMessages(library(viridis))
suppressPackageStartupMessages(library(reactable))
suppressPackageStartupMessages(library(DT))
suppressPackageStartupMessages(library(htmltools))
suppressPackageStartupMessages(library(matrixStats))
suppressPackageStartupMessages(library(tidytext))
suppressPackageStartupMessages(library(ggalluvial))
suppressPackageStartupMessages(library(ggrepel))

suppressPackageStartupMessages(library(igraph))
suppressPackageStartupMessages(library(ggraph))
suppressPackageStartupMessages(library(ComplexUpset))
suppressPackageStartupMessages(library(gt))

suppressPackageStartupMessages(library(cowplot))
suppressPackageStartupMessages(library(ggh4x))
suppressPackageStartupMessages(library(ggtext))

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(data.table))

suppressPackageStartupMessages(library(ranger))
suppressPackageStartupMessages(library(glmnet))
suppressPackageStartupMessages(library(foreach))
suppressPackageStartupMessages(library(doParallel))
suppressPackageStartupMessages(library(future))
suppressPackageStartupMessages(library(parallelly))

suppressPackageStartupMessages(library(mlr3))
suppressPackageStartupMessages(library(mlr3verse))
suppressPackageStartupMessages(library(mlr3learners))
# suppressPackageStartupMessages(library(mlr3measures))
suppressPackageStartupMessages(library(mlr3tuning))
suppressPackageStartupMessages(library(mlr3pipelines))
suppressPackageStartupMessages(library(paradox))

suppressPackageStartupMessages(library(caret))
suppressPackageStartupMessages(library(pROC))
suppressPackageStartupMessages(library(PRROC))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(scales))

### INPUT ARGUMENTS ----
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

allGI <- c(hnsc, esca_ad, esca_sq, stad, lihc, chol, paad, coad, read, coadread)

omics_order <- c("Expression", "Mutations", "CNV", "Methylation")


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


mutex_labels <- c(
  "met_snv_gain_over_VS_met_snv_gain_over" = "O-O (4vs4)",
  "met_snv_gain_over_VS_met_snv_loss_under" = "O-U (4vs4)",
  "met_snv_loss_under_VS_met_snv_gain_over" = "U-O (4vs4)",
  "met_snv_loss_under_VS_met_snv_loss_under" = "U-U (4vs4)",
  "met_snv_gain_over_VS_gain" = "O-Gain (4vs1)",
  "met_snv_gain_over_VS_loss" = "O-Loss (4vs1)",
  "met_snv_gain_over_VS_met" = "O-Met (4vs1)",
  "met_snv_gain_over_VS_over" = "O-Over (4vs1)",
  "met_snv_gain_over_VS_snv" = "O-Mut (4vs1)",
  "met_snv_gain_over_VS_under" = "O-Under (4vs1)",
  "met_snv_loss_under_VS_gain" = "U-Gain (4vs1)",
  "met_snv_loss_under_VS_loss" = "U-Loss (4vs1)",
  "met_snv_loss_under_VS_met" = "U-Met (4vs1)",
  "met_snv_loss_under_VS_over" = "U-Over (4vs1)",
  "met_snv_loss_under_VS_snv" = "U-Mut (4vs1)",
  "met_snv_loss_under_VS_under" = "U-Under (4vs1)",
  
  "gain_VS_gain" = "Gain-Gain",
  "gain_VS_loss" = "Gain-Loss",
  "gain_VS_met" = "Gain-Met",
  "gain_VS_over" = "Gain-Over",
  "gain_VS_snv" = "Gain-Mut",
  "gain_VS_under" = "Gain-Under",
  
  "loss_VS_gain" = "Loss-Gain",
  "loss_VS_loss" = "Loss-Loss",
  "loss_VS_met" = "Loss-Met",
  "loss_VS_over" = "Loss-Over",
  "loss_VS_snv" = "Loss-Mut",
  "loss_VS_under" = "Loss-Under",
  
  "met_VS_gain" = "Met-Gain",
  "met_VS_loss" = "Met-Loss",
  "met_VS_met" = "Met-Met",
  "met_VS_over" = "Met-Over",
  "met_VS_snv" = "Met-Mut",
  "met_VS_under" = "Met-Under",
  
  "over_VS_gain" = "Over-Gain",
  "over_VS_loss" = "Over-Loss",
  "over_VS_met" = "Over-Met",
  "over_VS_over" = "Over-Over",
  "over_VS_snv" = "Over-Mut",
  "over_VS_under" = "Over-Under",
  
  "snv_VS_gain" = "Mut-Gain",
  "snv_VS_loss" = "Mut-Loss",
  "snv_VS_met" = "Mut-Met",
  "snv_VS_over" = "Mut-Over",
  "snv_VS_snv" = "Mut-Mut",
  "snv_VS_under" = "Mut-Under",
  
  "under_VS_gain" = "Under-Gain",
  "under_VS_loss" = "Under-Loss",
  "under_VS_met" = "Under-Met",
  "under_VS_over" = "Under-Over",
  "under_VS_snv" = "Under-Mut",
  "under_VS_under" = "Under-Under"
)


## 0. Loading data ----
omics_data <- readRDS(file.path(fig_data_dir,"omics_data.rds"))
atac_genes <- readRDS(file.path(fig_data_dir,"atac_genes.rds"))
atac_samples <- readRDS(file.path(fig_data_dir,"atac_samples.rds"))
dsmfeatlabels <- readRDS(file.path(fig_data_dir,"dsmfeatlabels.rds"))
mutex_features <- readRDS(file.path(fig_data_dir,"mutex_features.rds"))
summary_dt <- readRDS(file.path(fig_data_dir,"summary_dt.rds"))
summary_dt_mutex <- readRDS(file.path(fig_data_dir,"summary_dt_mutex.rds"))
results_dt <- readRDS(file.path(fig_data_dir,"results_dt.rds"))
learner_wide <- readRDS(file.path(fig_data_dir,"learner_wide.rds"))
delta_fs <- readRDS(file.path(fig_data_dir,"delta_fs.rds"))
comparison_stats <- readRDS(file.path(fig_data_dir,"comparison_stats.rds"))
summary_dt_noweights <- readRDS(file.path(fig_data_dir,"summary_dt_noweights.rds"))
near_best_tbl_mix <- readRDS(file.path(fig_data_dir,"near_best_tbl_mix.rds"))
delta_tbl_mix <- readRDS(file.path(fig_data_dir,"delta_tbl_mix.rds"))
best_parsm_delta <- readRDS(file.path(fig_data_dir,"best_parsm_delta.rds"))
roc_curve <- readRDS(file.path(fig_data_dir,"roc_curves_dt.rds"))
pr_curve <- readRDS(file.path(fig_data_dir,"pr_curves_dt.rds"))
pr_baseline <- readRDS(file.path(fig_data_dir,"pr_baseline.rds"))
heat_gain <- readRDS(file.path(fig_data_dir,"heat_gain.rds"))
winner_map <- readRDS(file.path(fig_data_dir,"winner_map.rds"))
winner_importance <- readRDS(file.path(fig_data_dir,"winner_importance.rds"))
imp_curve_model <- readRDS(file.path(fig_data_dir,"imp_curve_model.rds"))
epi_gain_summary <- readRDS(file.path(fig_data_dir,"epi_gain_summary.rds"))






## 1. Figure 1 ----
### ... Samples and Genes by cancer type
allGI_dataSamples <- omics_data %>% relocate(omic) %>% mutate(Samples_TCGAv38 = as.numeric(Samples_TCGAv38)) %>%
  pivot_longer(cols = starts_with("Samples"), names_to = "Step", values_to = "Samples") %>% 
  mutate(Step = recode(Step, Samples_TCGAv38 = "Raw", Samples_prepr = "Prepr", Samples_input = "Input"),
         Step = factor(Step, levels = c("Raw", "Prepr", "Input")),
         CancerType = factor(CancerType, levels = allGI))

allGI_dataGenes <- omics_data %>% mutate(across(starts_with("Genes"), ~as.numeric(.x))) %>% 
  pivot_longer(cols = starts_with("Genes"), names_to = "Step", values_to = "Genes") %>%
  mutate(Step = recode(Step, Genes_TCGAv38 = "Raw", Genes_prepr = "Prepr", Genes_input = "Input"),
         Step = factor(Step, levels = c("Raw", "Prepr", "Input")),
         CancerType = factor(CancerType, levels = allGI))


p_allsamples <- ggplot(allGI_dataSamples, aes(Step, Samples, fill = omic)) +
  geom_col(position = position_dodge(width = 0.9), width = 0.7) +
  scale_fill_manual(values = omics_cols, name = "Omics") +
  facet_wrap(~CancerType, ncol = 5) +
  labs(title = "Sample counts across processing stages", x = NULL, y = "Samples",
       caption = "Raw: TCGA v38 source data | Prepr: after filtering | Input: final dataset") +
  theme(plot.caption = element_text(hjust = 0),
        legend.margin = margin(2, 0, 2, 0),
        legend.box.margin = margin(2, 0, 2, 0))

p_allgenes <- ggplot(allGI_dataGenes, aes(Step, Genes, fill = omic)) +
  geom_col(position = position_dodge(width = 0.9), width = 0.7) +
  scale_fill_manual(values = omics_cols, name = "Omics") +
  facet_wrap(~CancerType, ncol = 5) +
  labs(title = "Gene counts across processing stages", x = NULL, y = "Genes",
       caption = "Raw: TCGA v38 source data | Prepr: after filtering | Input: final dataset") +
  theme(plot.caption = element_text(hjust = 0),
        legend.margin = margin(2, 0, 2, 0),
        legend.box.margin = margin(2, 0, 2, 0))

p_atac_samples <- ggplot(atac_samples, aes(Stage, Count, fill = "ATAC")) +
  geom_col(width = 0.7) +
  scale_y_continuous(expand = c(0, 0)) +
  # scale_y_continuous(limits = c(0, 410), breaks = c(0,50,100,150,200,250,300,350,400)) +
  # scale_y_continuous(breaks = seq(0, 100, 20), limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = c(ATAC = ATAC), name = NULL) +
  labs(x = NULL, y = "Samples", caption = "PanCan = PanCan cohort | GI = GI cohort") +
  theme(legend.margin = margin(2, 0, 2, 0),
        legend.box.margin = margin(2, 0, 2, 0))

p_atac_genes <- ggplot(atac_genes %>% filter(Stage != "Peaks"), aes(Stage, Count, fill = "ATAC")) +
  geom_col(width = 0.7) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_fill_manual(values = c(ATAC = ATAC), name = NULL) +
  coord_cartesian(ylim = c(0, 25000)) +
  labs(x = NULL, y = NULL) +
  theme(legend.margin = margin(2, 0, 2, 0),
        legend.box.margin = margin(2, 0, 2, 0))

title_A <- wrap_elements(grid::textGrob("A   Sample counts", x = 0, hjust = 0,
                                        gp = grid::gpar(fontsize = 16, fontface = "bold")))

title_B <- wrap_elements(grid::textGrob("B   Gene counts", x = 0, hjust = 0,
                                        gp = grid::gpar(fontsize = 16, fontface = "bold")))

(title_A / 
    ((p_allsamples + labs(title = NULL, caption = NULL) | 
        p_atac_samples + labs(caption = NULL)) + plot_layout(widths = c(7, 1))) /
    title_B / 
    ((p_allgenes + 
        labs(title = NULL,
             caption =
               "Raw: TCGA v38 source data | Prepr: after filtering | Input: final dataset.\nPanCan = PanCan cohort | GI = GI cohort") | 
        p_atac_genes) + 
       plot_layout(widths = c(7, 1)))) +
  plot_layout(heights = c(0.12, 1, 0.12, 1), guides = "collect") &
  theme(legend.position = "top",
        plot.tag = element_text(face = "bold", size = 16),
        plot.tag.position = c(0,1),
        plot.caption = element_text(size = 11),
        # axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1),
        legend.text = element_text(size = 12))


save_plot((title_A / 
             ((p_allsamples + labs(title = NULL, caption = NULL) | 
                 p_atac_samples + labs(caption = NULL)) + plot_layout(widths = c(7, 1))) /
             title_B / 
             ((p_allgenes + 
                 labs(title = NULL,
                      caption =
                        "Raw: TCGA v38 source data | Prepr: after filtering | Input: final dataset.\nPanCan = PanCan cohort | GI = GI cohort") | 
                 p_atac_genes) + 
                plot_layout(widths = c(7, 1)))) +
            plot_layout(heights = c(0.12, 1, 0.12, 1), guides = "collect") &
            theme(legend.position = "top",
                  plot.tag = element_text(face = "bold", size = 16),
                  plot.tag.position = c(0,1),
                  plot.caption = element_text(size = 11),
                  # axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1),
                  legend.text = element_text(size = 12)), width = 13,
          "Fig1_sample_gene_retention")




## 2. Figure 2 ----
feature_colours <- c(rep(DEA,  length(grep("^dea", features))),
                     rep(CORR, length(grep("^correlexpr", features))),
                     rep(ATAC, length(grep("^ATAC", features))),
                     rep(PATHS, length(grep("^paths", features))) )

names(feature_colours) <- features

feature_labels_col <- sprintf("<span style='color:%s'>%s</span>",
                              feature_colours[features],
                              feature_labels[features])


feature_colours_mutex <- c(rep(MUTEX, length(mutex_features)))
names(feature_colours_mutex) <- mutex_features

feature_labels_col_mutex <- sprintf("<span style='color:%s'>%s</span>",
                                    feature_colours_mutex[mutex_features],
                                    mutex_labels[mutex_features])


cancer_n <- sapply(dsmfeatlabels, nrow)
cancer_labels <- names(cancer_n)
names(cancer_labels) <- names(cancer_n)




p_fams <- ggplot(summary_dt, aes(x = Cancer, y = Feature, fill = HeatmapScore)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  geom_tile(data = summary_dt[SigStatus == "Missing"], fill = "white") +
  geom_tile(data = summary_dt[SigStatus == "NS"], fill = "#170F3CFF") + # "#170F3CFF"
  geom_tile(data = summary_dt[SigStatus == "Sig"], aes(fill = HeatmapScore)) +
  facet_grid2(Family ~ ., scales = "free_y", space = "free_y", switch = "y") +
  geom_text(data = summary_dt[Pvalue < 0.05], aes(label = Signif, colour = StarColor), fontface = "bold",
            size = 3.5, hjust = 0.5, vjust = 0.8) +
  scale_y_discrete(labels = feature_labels_col) +
  scale_x_discrete(labels = cancer_labels) +
  scale_fill_viridis_c(option = "magma", na.value = "grey70", begin = 0.15, limits = c(0, 2.01)) +
  scale_colour_identity() +
  labs(fill = "Wilcoxon\nsignificance\nscore", y = NULL) +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0),
        legend.title = element_text(size = 9),
        legend.text = element_text(size = 7),
        axis.title = element_text(face = "bold"),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 10), #, hjust = 1
        axis.text.y = ggtext::element_markdown(size = 10, face = "bold"),
        strip.text.y = element_blank(),
        strip.placement = "outside",
        strip.text = element_text(face = "bold", size = 10, colour = "black"),
        strip.switch.pad.wrap = unit(2, "mm"),
        strip.text.y.left = element_text(angle = 0, face = "bold", vjust = 1, hjust = 1),
        plot.caption = element_text(size = 10, hjust = 1),
        strip.background = element_rect(colour = "white"),
        panel.grid = element_blank())

p_mutex <- ggplot(summary_dt_mutex, aes(x = Cancer, y = Feature, fill = HeatmapScore)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  geom_tile(data = summary_dt_mutex[SigStatus == "Missing"], fill = "white") +
  geom_tile(data = summary_dt_mutex[SigStatus == "NS"], fill = "#170F3CFF") +
  geom_tile(data = summary_dt_mutex[SigStatus == "Sig"], aes(fill = HeatmapScore)) +
  facet_grid2(Family ~ ., scales = "free_y", space = "free_y", switch = "y") +
  geom_text(data = summary_dt_mutex[Pvalue < 0.05], aes(label = Signif, colour = StarColor), fontface = "bold",
            size = 3.5, hjust = 0.5, vjust = 0.8) +
  scale_y_discrete(labels = feature_labels_col_mutex) +
  scale_x_discrete(labels = cancer_labels) +
  scale_fill_viridis_c(option = "magma", na.value = "grey70", begin = 0.15, limits = c(0, 2.01)) +
  scale_colour_identity() +
  labs(fill = "Wilcoxon\nsignificance\nscore", y = NULL) +
  # ,
  #      caption =
  #        "Wilcoxon rank-sum tests comparing feature values between SL and NON-SL pairs.
  #      Tile colors correspond to a transformed significance score (log10(-log10(P)+1)).
  #      White cells indicate unavailable comparisons.
  #      * p<0.05; ** p<0.01; *** p<0.001; **** p<0.0001") +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0),
        legend.title = element_text(size = 9),
        legend.text = element_text(size = 7),
        axis.title = element_text(face = "bold"),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 10), #, hjust = 1
        axis.text.y = ggtext::element_markdown(size = 10, face = "bold"),
        strip.text.y = element_blank(),
        strip.placement = "outside",
        strip.text = element_text(face = "bold", size = 10, colour = "black"),
        strip.switch.pad.wrap = unit(2, "mm"),
        strip.text.y.left = element_text(angle = 0, face = "bold", vjust = 1, hjust = 1),
        plot.caption = element_text(size = 10, hjust = 1),
        strip.background = element_rect(colour = "white"),
        panel.grid = element_blank())

(p_fams | p_mutex) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right",
        plot.caption = element_text(size = 11),
        axis.text = element_text(size = 12),
        legend.title = element_text(size = 11),
        legend.text = element_text(size = 10))



save_plot(
  (p_fams | p_mutex) +
    plot_layout(guides = "collect") &
    theme(legend.position = "right",
          plot.caption = element_text(size = 11),
          axis.text = element_text(size = 12),
          legend.title = element_text(size = 11),
          legend.text = element_text(size = 10)),
  "Fig2_feature_discrimination_heatmap")


## 3. Figure 3 ----
# saveRDS(results_dt_bp, "/mnt/CCBdata/projects/SynthLeth/004_slmodels/005_figures_manuscript/results_dt.rds")

omicsgroup_cols <- c(
  GEN            = "#5B7BE3",
  Tx             = "#2CA25F",
  EPI            = "#7E57C2",
  "EPI-informed" = "#D97706",
  "GEN+EPI"      = "#F28E2B"
)

learner_cols <- c(
  EN  = "#9C755F",
  RF  = "#76B7B2",
  XGB = "#CC79A7"
)




feature_counts <- unique(results_dt[, .(FeatureModel, FeatureSpace)])[, .N, by = FeatureSpace]

p_featuresbar <- ggplot(feature_counts, aes(FeatureSpace, N, fill = FeatureSpace)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = N), vjust = -0.4, size = 4) +
  # coord_cartesian(ylim = c(0, 75)) +
  scale_fill_manual(values = omicsgroup_cols) +
  scale_y_continuous(breaks = seq(0, 120, 20), limits = c(0, 120), expand = expansion(mult = c(0, 0.02))) +
  # scale_x_discrete(labels = c(GEN = "GEN", EPI = "EPI", "GEN+EPI" = " GEN\n+ EPI")) +
  labs(x = "Feature space", y = "Unique models", fill = "Feature space") +
  theme_sl()


p_pr_omics <- ggplot(results_dt, aes(FeatureSpace, PR_AUC_mean)) +
  geom_violin(fill = "white", colour = "grey50", alpha = 1, trim = FALSE) +
  # geom_boxplot(width = 0.10, outlier.shape = NA, fill = "white", alpha = 0.8) +
  geom_jitter(aes(colour = Learner), alpha = 0.7, width = 0.15, size = 0.8) +
  facet_grid(DSM ~ Cancer, scales = "free_y") +
  # facet_grid(DSM ~ Cancer) +
  # scale_fill_manual(values = omicsgroup_cols) +
  scale_colour_manual(values = learner_cols,
                      guide = guide_legend(override.aes = list(shape = 15, size = 5, alpha = 1))) +
  scale_x_discrete(labels = c(GEN = "GEN", EPI = "EPI", "GEN+EPI" = " GEN\n+ EPI")) +
  labs(y = "PR-AUC", x = "Feature space", colour = "Algorithm") +
  theme_bw(base_size = 12) +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        legend.position = "top",
        legend.title = element_text(face = "bold"),
        strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(face = "bold"))


results_dt[, FeatureGroup := ifelse(FeatureSpace == "GEN", "GEN", "EPI-informed")]

p_pr_learners <- ggplot(results_dt, aes(Learner, PR_AUC_mean, fill = Learner)) +
  geom_violin(alpha = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  scale_fill_manual(values = learner_cols) +
  facet_grid(DSM ~ FeatureSpace) +
  labs(y = "PR-AUC", x = "Algorithm", fill = "Algorithm") +
  theme_bw(base_size = 12) +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        legend.position = "none",
        legend.title = element_text(face = "bold"),
        strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(face = "bold"))

p_pr_learners2 <- ggplot(results_dt, aes(FeatureSpace, PR_AUC_mean, fill = FeatureSpace)) +
  geom_violin(alpha = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  scale_fill_manual(values = omicsgroup_cols) +
  scale_x_discrete(labels = c(GEN = "GEN", EPI = "EPI", "GEN+EPI" = " GEN\n+ EPI")) +
  facet_grid(DSM ~ Learner) +
  labs(y = "PR-AUC", x = "Feature space", fill = "Feature space") +
  theme_bw(base_size = 12) +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        legend.position = "none",
        legend.title = element_text(face = "bold"),
        strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(face = "bold")) +
  guides(fill = "none")


p_roc_omics <- ggplot(results_dt, aes(FeatureSpace, ROC_AUC_mean)) +
  geom_violin(fill = "white", colour = "grey50", alpha = 1, trim = FALSE) +
  # geom_boxplot(width = 0.10, outlier.shape = NA, fill = "white", alpha = 0.8) +
  geom_jitter(aes(colour = Learner), alpha = 0.7, width = 0.15, size = 0.8) +
  facet_grid(DSM ~ Cancer, scales = "free_y") +
  # facet_grid(DSM ~ Cancer) +
  # scale_fill_manual(values = omicsgroup_cols) +
  scale_colour_manual(values = learner_cols,
                      guide = guide_legend(override.aes = list(shape = 15, size = 5, alpha = 1))) +
  scale_x_discrete(labels = c(GEN = "GEN", EPI = "EPI", "GEN+EPI" = " GEN\n+ EPI")) +
  labs(y = "PR-AUC", x = "Feature space", colour = "Algorithm") +
  theme_bw(base_size = 12) +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        legend.position = "top",
        legend.title = element_text(face = "bold"),
        strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(face = "bold"))


p_roc_learners <- ggplot(results_dt, aes(Learner, ROC_AUC_mean, fill = Learner)) +
  geom_violin(alpha = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  scale_fill_manual(values = learner_cols) +
  facet_grid(DSM ~ FeatureSpace) +
  labs(y = "ROC-AUC", x = "Algorithm", fill = "Algorithm") +
  theme_bw(base_size = 12) +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        legend.position = "top",
        legend.title = element_text(face = "bold"),
        strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(face = "bold")) +
  guides(fill = "none")



p_roc_learners2 <- ggplot(results_dt, aes(FeatureSpace, ROC_AUC_mean, fill = FeatureSpace)) +
  geom_violin(alpha = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  scale_fill_manual(values = omicsgroup_cols) +
  scale_x_discrete(labels = c(GEN = "GEN", EPI = "EPI", "GEN+EPI" = " GEN\n+ EPI")) +
  facet_grid(DSM ~ Learner) +
  labs(y = "ROC-AUC", x = "Feature space", fill = "Feature space") +
  theme_bw(base_size = 12) +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        legend.position = "top",
        legend.title = element_text(face = "bold"),
        strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(face = "bold")) +
  guides(fill = "none")



summary(learner_wide[, .("RF vs EN", "RF vs XGB", "EN vs XGB")], na.rm = TRUE)

learner_long <- melt(learner_wide, measure.vars = c("XGB vs EN", "RF vs EN", "RF vs XGB"))
meds <- learner_long[, .(med = median(value, na.rm = TRUE)), by = variable]

med_labels <- meds[, setNames(sprintf("%s\n(Median = %.3f)", variable, med), variable)]

p_deltalearner <- ggplot(learner_long, aes(variable, value)) +
  geom_violin(fill = "grey90") +
  geom_boxplot(width = 0.15) +
  geom_hline(yintercept = 0, linetype = 2)+
  # geom_text(data = meds, aes(variable, med, label = sprintf("Median = %.3f", med)), inherit.aes = FALSE) +
  scale_x_discrete(labels = med_labels) +
  # scale_x_discrete(labels = c("XGB vs EN" = " XGB\n vs\nEN",
  #                             "RF vs EN" = "RF\nvs\nEN",
  #                             "RF vs XGB" = " RF\n vs\nXGB")) +
  labs(y = "Δ PR-AUC", x = "") +
  theme_sl() +
  theme(axis.text = element_text(size = 10))


# test whether median delta differs from 0
stat_delta <- learner_long[,
                           .(p = wilcox.test(value, mu = 0)$p.value),
                           by = variable]

stat_delta[, p.adj := p.adjust(p, method = "BH")]
stat_delta[, label := fifelse(p.adj < 1e-4, "****",
                              fifelse(p.adj < 1e-3, "***",
                                      fifelse(p.adj < 1e-2, "**",
                                              fifelse(p.adj < 0.05, "*", "ns"))))]

# place stars above violins
stat_delta[, y := max(learner_long$value, na.rm = TRUE) * 1.15]

p_deltalearner +
  geom_text(data = stat_delta, aes(variable, y, label = sprintf("p = %.2e", p)), inherit.aes = FALSE)


learner_wide_roc <- dcast(results_dt,
                          Cancer + DSM + FeatureModel + FeatureSpace ~ Learner,
                          value.var = "ROC_AUC_mean")

learner_wide_roc[, "XGB vs EN" := XGB - EN]
learner_wide_roc[, "RF vs EN" := RF - EN]
learner_wide_roc[, "RF vs XGB" := RF - XGB]

learner_long_roc <- melt(learner_wide_roc, measure.vars = c("XGB vs EN", "RF vs EN", "RF vs XGB"))
meds_roc <- learner_long_roc[, .(med = median(value)), by = variable]

p_deltalearner_roc <- ggplot(learner_long_roc, aes(variable, value)) +
  geom_violin(fill = "grey90") +
  geom_boxplot(width = 0.15) +
  geom_hline(yintercept = 0, linetype = 2)+
  geom_text(data = meds_roc, aes(variable, med, label = sprintf("%.3f", med)), vjust = -1, inherit.aes = FALSE) +
  scale_x_discrete(labels = c("XGB vs EN" = " XGB\n vs\nEN",
                              "RF vs EN" = "RF\nvs\nEN",
                              "RF vs XGB" = " RF\n vs\nXGB")) +
  labs(y = "Δ ROC-AUC", x = "") +
  theme_sl()




delta_fs_long <- melt(delta_fs, measure.vars = c("EPI vs GEN", "GEN+EPI vs EPI", "GEN+EPI vs GEN"))
meds_fs <- delta_fs_long[, .(med = median(value, na.rm = TRUE)), by = variable]
med_fs_labels <- meds_fs[, setNames(sprintf("%s\n(Median = %.3f)", variable, med), variable)]


fs_med <- results_dt[,
                        .(PR = median(PR_AUC_mean)),
                        by = .(Cancer, DSM, Learner, FeatureSpace)]

ggplot(delta_fs_long, aes(variable, value)) +
  geom_violin(fill = "grey90") +
  geom_boxplot(width = 0.15) +
  geom_hline(yintercept = 0, linetype = 2)+
  # geom_text(data = meds, aes(variable, med, label = sprintf("Median = %.3f", med)), inherit.aes = FALSE) +
  scale_x_discrete(labels = med_fs_labels) +
  # scale_x_discrete(labels = c("XGB vs EN" = " XGB\n vs\nEN",
  #                             "RF vs EN" = "RF\nvs\nEN",
  #                             "RF vs XGB" = " RF\n vs\nXGB")) +
  labs(y = "Δ PR-AUC", x = "") +
  theme_sl() +
  theme(axis.text = element_text(size = 10))



wilcox.test(delta_fs_long[variable=="GEN+EPI vs GEN"]$value,
            mu = 0)

# Wilcoxon signed rank test with continuity
# correction
# 
# data:  delta_fs_long[variable == "GEN+EPI vs GEN"]$value
# V = 2946, p-value = 0.0003024
# alternative hypothesis: true location is not equal to 0

wilcox.test(delta_fs_long[variable=="EPI vs GEN"]$value,
            mu = 0)


results_dt[,
              .(MedianPR = median(PR_AUC_mean)),
              by = Cancer][order(-MedianPR)]


results_dt[,
              .(MedianPR = median(PR_AUC_mean)),
              by = .(Cancer,DSM)][order(-MedianPR)]

# Wilcoxon signed rank test with continuity
# correction
# 
# data:  delta_fs_long[variable == "EPI vs GEN"]$value
# V = 2513, p-value = 0.06134
# alternative hypothesis: true location is not equal to 0


comparisons <- list(c("EN", "RF"),
                    c("RF", "XGB"),
                    c("EN", "XGB"))

comparisons2 <- list(c("GEN", "EPI"),
                     c("EPI", "GEN+EPI"),
                     c("GEN", "GEN+EPI"))




comparisons_fs <- list(c("GEN", "EPI"),
                       c("EPI", "GEN+EPI"),
                       c("GEN", "GEN+EPI"))

p_pr_omics +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))) +
  stat_compare_means(comparisons = comparisons_fs, method = "wilcox.test",
                     label = "p.signif", size = 3, step.increase = 0.1)


p_featuresbar  <- p_featuresbar  + labs(tag = "A")
p_pr_learners2 <- p_pr_learners2 + labs(tag = "B") 
p_pr_learners  <- p_pr_learners  + labs(tag = "C")
p_deltalearner <- p_deltalearner + labs(tag = "D")
p_pr_omics     <- p_pr_omics     + labs(tag = "E") + theme(plot.tag.position = c(0, 1.05))


p_top <- (p_featuresbar | p_pr_learners2 | p_pr_learners + guides(fill = "none") |
            p_deltalearner +
            geom_text(data = stat_delta[label != "ns"], aes(variable, y, label = label),
                      fontface = "bold", size = 5, inherit.aes = FALSE)) +
  plot_layout(widths =  c(1.3, 2.3, 2.3, 1.3)) &
  theme(plot.tag.position = c(0, 0.88))

(p_top / p_pr_omics) +
  plot_layout(heights = c(1, 1.5), guides = "collect") &
  theme(legend.position = "top",
        legend.margin = margin(b = 10),
        legend.box.margin = margin(b = 10),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 10),
        plot.tag = element_text(face = "bold", size = 16))


p2_featuresbar  <- p_featuresbar  + labs(tag = "A") + theme(plot.tag.position = c(0, 0.8))
p2_deltalearner <- p_deltalearner  + 
  geom_text(data = stat_delta, aes(variable, y, label = sprintf("p = %.2e", p)), inherit.aes = FALSE) + 
  labs(tag = "B") + theme(plot.tag.position = c(0, 0.8))
p2_pr_learners2 <- p_pr_learners2 + labs(tag = "C") 
p2_pr_learners  <- p_pr_learners  + labs(tag = "D")
p2_pr_omics     <- p_pr_omics     + labs(tag = "E") + theme(plot.tag.position = c(0, 1.05))

p_top2 <- (p2_featuresbar |
             (p2_deltalearner) | 
             (p2_pr_learners2 +
                coord_cartesian(ylim = c(0.2, 1), ) +
                stat_compare_means(comparisons = comparisons2, method = "wilcox.test",
                                   label = "p.signif", step.increase = 0.11, vjust = 0.1, size = 3)) |
             (p2_pr_learners +
                coord_cartesian(ylim = c(0.2, 1), ) +
                stat_compare_means(comparisons = comparisons, method = "wilcox.test",
                                   label = "p.signif", step.increase = 0.11, vjust = 0.1, size = 3))
) +
  plot_layout(ncol = 2, nrow = 2, heights = c(1, 3), guides = "collect") &
  theme(legend.position = "top",
        legend.margin = margin(b = 2),
        legend.box.margin = margin(b = 20),
        # plot.tag.position = c(0, 0.88),
        plot.tag = element_text(face = "bold", size = 16))

p_top2 +
  plot_annotation(caption = "* p<0.05; ** p<0.01; *** p<0.001; **** p<0.0001")

p_pr_omics +
  labs(tag = "E") +
  theme(legend.position = "none",
        # plot.tag.position = c(0, 1.05),
        plot.tag = element_text(face = "bold", size = 16))

## 15 x 13
(p_top2) /
  (p_pr_omics +
     labs(tag = "E") +
     theme(legend.position = "none",
           # plot.tag.position = c(0, 1.05),
           plot.tag = element_text(face = "bold", size = 16))) +
  plot_layout(heights = c(2.5, 1)) 
# Across most cancer types and DSM settings, EPI models substantially outperformed GEN models, whereas integrated GEN+EPI models provided limited gains beyond EPI alone.


save_plot((p_top2) /
            (p_pr_omics +
               labs(tag = "E") +
               theme(legend.position = "none",
                     # plot.tag.position = c(0, 1.05),
                     plot.tag = element_text(face = "bold", size = 16))) +
            plot_layout(heights = c(2.5, 1)), height = 14,
          "Fig3_overview_feature_space_algorithm"
)



## 4. Figure 4 ----
p_genepi_heatmap <- ggplot(comparison_stats, aes(DSM, Cancer, fill = DeltaMedian)) +
  geom_tile() +
  # geom_text(aes(label = paste0(sprintf("%.3f", DeltaMedian), "\n", Sig)), size = 3) +
  # geom_text(aes(label = ifelse(Sig == "", sprintf("%.3f", DeltaMedian),
  #                              paste0(sprintf("%.3f", DeltaMedian), "\n", Sig)),
  #               colour = txt_col), size = 4) +
  geom_text(aes(label = Sig, colour = txt_col), size = 4) +
  scale_colour_identity() +
  facet_wrap(~ Comparison) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, name = "Median Δ PR-AUC", limits = c(-0.08, 0.08)) +
  theme_sl() +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        legend.position = "right",
        legend.title = element_text(face = "bold"),
        strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(face = "bold", size = 12),
        plot.caption = element_text(size = 8, hjust = 1)) +
  guides(fill = guide_colorbar(title.theme = element_text(face = "bold"))) +
  labs(caption = "Significance: * FDR < 0.05, ** FDR < 0.01, *** FDR < 0.001")


p_modelin005_mix <- ggplot(near_best_tbl_mix, aes(DSM, Cancer, fill = NWithin005)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.0f", NWithin005), colour = TextCol), size = 4) +
  facet_wrap(~ FeatureSpace) +
  scale_fill_viridis_c(option = "magma") +
  scale_colour_identity() +
  labs(fill = "Optimal models\n(Δ PR-AUC ≤ 0.005)") +
  # labs(fill = "Near-optimal models\n(Δ PR-AUC ≤ 0.005)") +
  theme_sl() +
  theme(legend.position = "right") +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))

p_mediandelta_mix <- ggplot(delta_tbl_mix, aes(DSM, Cancer, fill = GapOutside005)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.3f", GapOutside005), colour = TextCol), size = 4) +
  facet_wrap(~ FeatureSpace) +
  scale_fill_viridis_c(option = "magma", direction = -1) +
  scale_colour_identity() +
  labs(fill = "Performance loss\n(Δ PR-AUC > 0.005)") +
  # labs(fill = "Performance gap\n(Δ PR-AUC > 0.005)") +
  theme_sl() +
  theme(legend.position = "right") +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5))



summary_dt_noweights[,
                     .(MedianSD = median(PR_AUC_sd),
                       MeanSD = mean(PR_AUC_sd))]

summary_dt_noweights[,
                     .(MedianSD = median(PR_AUC_sd),
                       MeanSD   = mean(PR_AUC_sd),
                       SD_Q25   = quantile(PR_AUC_sd, 0.25),
                       SD_Q75   = quantile(PR_AUC_sd, 0.75))]


best_models_sd <- summary_dt_noweights[,
                                       .SD[which.max(PR_AUC_mean)],
                                       by = .(Cancer, DSM)]

best_models_sd[,
               .(MedianSD = median(PR_AUC_sd),
                 MeanSD   = mean(PR_AUC_sd),
                 Q25      = quantile(PR_AUC_sd, 0.25),
                 Q75      = quantile(PR_AUC_sd, 0.75))]




delta_pr <- 0.005

best_parsimonious_models <- results_dt[, {
  best_pr <- max(PR_AUC_mean)
  candidates <- .SD[PR_AUC_mean >= best_pr - delta_pr]
  winner <- candidates[which.min(TotalFeatures)]
  winner[, DeltaPR := best_pr - PR_AUC_mean]
  winner
},
by = .(Cancer, DSM, FeatureSpace)]

best_parsimonious_models[order(-DeltaPR),
                         .(Cancer, DSM, FeatureSpace, FeatureSpaceTx, FeatureModel, TotalFeatures, PR_AUC_mean, DeltaPR)]


best_roc_models <- results_dt[, .SD[which.max(ROC_AUC_mean)], by = .(Cancer, DSM, FeatureSpace)]

winner_tbl <- dcast(best_parsimonious_models[, .(Cancer, DSM, FeatureSpace,
                                                 Winner = paste(Catalog, FeatureModel, Learner, sep = " | "),
                                                 PRAUC = round(PR_AUC_mean, 3))],
                    Cancer + DSM ~ FeatureSpace,
                    value.var = c("Winner", "PRAUC"))

winning_runs <- unique(
  best_parsimonious_models[, .(Cancer, DSM, FeatureSpace, FeatureSpaceTx, Approach, FeatureModel,
                               Label, ShortLabel, Learner, run)])



best_parsm_delta <- dcast(best_parsimonious_models,
                          Cancer + DSM ~ FeatureSpace,
                          value.var = "PR_AUC_mean")

best_parsm_delta[, BestSingleSpace := pmax(GEN, EPI)]
best_parsm_delta[, Delta_INT := `GEN+EPI` - BestSingleSpace]
best_parsm_delta[, Delta_EPI := EPI - GEN]
best_parsm_delta[, TextCol := ifelse(Delta_INT > 0.02, "white", "black")]
best_parsm_delta[, Cancer := factor(Cancer, levels = rev(allGI))]
best_parsm_delta[, Delta_INT := pmax(0, Delta_INT)]
best_parsm_delta[, BestType := ifelse(GEN >= EPI, "GEN", "EPI")]
best_parsm_delta[, Label := paste0(sprintf("%.3f", Delta_INT), "\n", BestType)]
best_parsm_delta[, FillVal := ifelse(BestType == "GEN", Delta_INT, -Delta_INT)]

lim <- max(abs(best_parsm_delta$FillVal))


p_deltaINT <- ggplot(best_parsm_delta, aes(DSM, Cancer)) +
  geom_tile(aes(fill = FillVal), color = "white") +
  # geom_text(aes(label = Label)) +
  geom_text(aes(label = sprintf("%.03f", Delta_INT), colour = TextCol), size = 4) +
  # geom_text(aes(label = sprintf("%.03f", Delta_INT), colour = TextCol)) +
  # scale_fill_viridis_c(option = "magma", name ="Δ PR-AUC") +
  # scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
  #                      midpoint = 0, limits = c(-lim, lim)) +
  # scale_fill_manual(values = omicsgroup_cols) +
  # # scale_alpha_continuous(range = c(0.2, 1)) +
  # scale_alpha_continuous(range = c(0.2, 1), breaks = c(0, 0.01, 0.02, 0.03),
  #                        labels = scales::number_format(accuracy = 0.01)) +
  scale_fill_gradient2(low = omicsgroup_cols[[3]], mid = "white", high = omicsgroup_cols[[1]],
                       midpoint = 0, limits = c(-lim, lim), breaks = c(-lim, lim),
                       labels = c("EPI\n", "\nGEN"),
                       name = "GEN+EPI gain over\nbest parsimonious\nGEN/EPI model\n(Δ PR-AUC)") +
  scale_colour_identity() +
  labs(fill = "Best single space") +
  theme_sl() +
  theme(legend.position = "right") 



deltaINT_stat <- best_parsm_delta[,
                                  .(p = wilcox.test(Delta_INT, mu = 0)$p.value),
                                  by = .(Cancer, DSM)]


deltaINT_stat[, p.adj := p.adjust(p, method = "BH")]


p_deltaINT +
  geom_tile(data = deltaINT_stat[p.adj < 0.05],
            fill = NA,
            colour = "black",
            linewidth = 1)


best_parsm_delta[,
                 .(p = wilcox.test(Delta_INT, mu = 0)$p.value),
                 by = .(Cancer, DSM)]



p_genepi_heatmap  <- p_genepi_heatmap  + labs(tag = "A", x = NULL) + theme(legend.title = element_text(size = 11),
                                                                           legend.text = element_text(size = 10))
p_modelin005_mix  <- p_modelin005_mix  + labs(tag = "C", x = NULL) + theme(legend.title = element_text(size = 11),
                                                                           legend.text = element_text(size = 10))
p_deltaINT        <- p_deltaINT        + labs(tag = "B", x = NULL) + theme(legend.title = element_text(size = 11),
                                                                           legend.text = element_text(size = 10))
p_mediandelta_mix <- p_mediandelta_mix + labs(tag = "D", x = NULL) + theme(legend.title = element_text(size = 11),
                                                                           legend.text = element_text(size = 10))
# 
# (p_genepi_heatmap | p_modelin005_mix |
#     p_deltaINT | p_mediandelta_mix) +
#   plot_layout(ncol = 2, nrow = 2, widths = c(2, 2)) &
#   theme(plot.tag = element_text(face = "bold", size = 18),
#         plot.tag.position = c(0, 1))

(p_genepi_heatmap | p_deltaINT |
    p_modelin005_mix | p_mediandelta_mix) +
  plot_layout(ncol = 2, nrow = 2) &
  theme(plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0, 1))
# axis.text = element_text(size = 11))


save_plot((p_genepi_heatmap | p_deltaINT |
             p_modelin005_mix | p_mediandelta_mix) +
            plot_layout(ncol = 2, nrow = 2) &
            theme(plot.tag = element_text(face = "bold", size = 18),
                  plot.tag.position = c(0, 1)), width = 17,
          "Fig4_feature_spaces_heatmaps"
)


## 5. Figure 5 ----
best_epi_like <- best_parsimonious_models[
  FeatureSpace %in% c("EPI", "GEN+EPI"), {
    best_pr <- max(PR_AUC_mean)
    candidates <- .SD[PR_AUC_mean >= best_pr - delta_pr]
    candidates[which.min(TotalFeatures)]
  },
  by = .(Cancer, DSM) ]

best_gen <- best_parsimonious_models[FeatureSpace == "GEN"]


best_gen[, CurveGroup := "GEN"]
best_epi_like[, CurveGroup := "EPI-informed"]

best_curve_models <- rbindlist(list(best_gen, best_epi_like), fill = TRUE)


roc_panel_info <- unique(roc_curve[, .(Cancer, DSM, CurveGroup, ShortLabel, ROC_AUC)])
roc_panel_info[CurveGroup == "GEN", `:=`(x = 1, y = 0.23)]
roc_panel_info[CurveGroup == "EPI-informed", `:=`(x = 1, y = 0.05)]
roc_panel_info[, PlotLabel := paste0(ShortLabel, " (", sprintf("%.2f", ROC_AUC), ")")]

pr_panel_info1 <- unique(pr_curve[, .(Cancer, DSM, CurveGroup, ShortLabel, PR_AUC)])
pr_panel_info1[CurveGroup == "GEN", `:=`(x = 0, y = 0.55)]
pr_panel_info1[CurveGroup == "EPI-informed", `:=`(x = 0, y = 0.4)]
pr_panel_info1[, PlotLabel := paste0(ShortLabel, " (", sprintf("%.2f", PR_AUC), ")")]

pr_panel_info2 <- unique(pr_curve[, .(Cancer, DSM, CurveGroup, ShortLabel, PR_AUC)])
pr_panel_info2[CurveGroup == "GEN", `:=`(x = 1, y = 0.93)]
pr_panel_info2[CurveGroup == "EPI-informed", `:=`(x = 1, y = 0.76)]
pr_panel_info2[, LabelWrap := ifelse(nchar(ShortLabel) > 18,
                                     str_wrap(ShortLabel, width = 18),
                                     ShortLabel)]
pr_panel_info2[, PlotLabel := paste0(LabelWrap, " (", sprintf("%.2f", PR_AUC), ")")]


pr_panel_info3 <- unique(pr_curve[, .(Cancer, DSM, CurveGroup, ShortLabel, PR_AUC)])
pr_panel_info3[CurveGroup == "GEN", `:=`(x = 1, y = 0.93)]
pr_panel_info3[CurveGroup == "EPI-informed", `:=`(x = 1, y = 0.73)]
pr_panel_info3[, LabelWrap := ifelse(nchar(ShortLabel) > 22,
                                     str_wrap(ShortLabel, width = 22),
                                     ShortLabel)]
pr_panel_info3[, PlotLabel := paste0(LabelWrap, " (", sprintf("%.2f", PR_AUC), ")")]


make_dsm_rocplot <- function(dsm_name) {
  
  ggplot(roc_curve[DSM == dsm_name], aes(FPR, TPR, colour = CurveGroup)) +
    geom_path(linewidth = 1.1) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60") +
    geom_text(data = roc_panel_info[DSM == dsm_name], aes(x = x, y = y, label = PlotLabel, colour = CurveGroup),
              inherit.aes = FALSE, hjust = 1, size = 2.8, fontface = "bold", lineheight = 1, show.legend = FALSE) +
    facet_wrap(~ Cancer, ncol = 5) +
    scale_colour_manual(values = omicsgroup_cols) +
    # labs(x = "FPR", y = "TPR") +
    # theme_sl() +
    theme_bw(base_size = 11) +
    theme(panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.5),
          strip.background = element_rect(fill = "white", colour = "grey40"),
          strip.text = element_text(face = "bold", size = 10),
          axis.title = element_text(face = "bold", size = 12),
          axis.text = element_text(colour = "black"),
          plot.title = element_text(face = "bold", hjust = 0)
          # legend.position = "none"
    ) +
    labs(x = "1 − Specificity", y = "Sensitivity", colour = NULL) +
    theme(plot.title = element_blank())
  
}

p_rocdsm1 <- make_dsm_rocplot("DSM1")
p_rocdsm2 <- make_dsm_rocplot("DSM2")
p_rocdsm3 <- make_dsm_rocplot("DSM3")

dsm1_title <- wrap_elements(textGrob("DSM1", x = 0, hjust = 0, gp = gpar(fontsize = 14, fontface = "bold")))
dsm2_title <- wrap_elements(textGrob("DSM2", x = 0, hjust = 0, gp = gpar(fontsize = 14, fontface = "bold")))
dsm3_title <- wrap_elements(textGrob("DSM3", x = 0, hjust = 0, gp = gpar(fontsize = 14, fontface = "bold")))

final_rocplot <- (dsm1_title / p_rocdsm1 / 
                    dsm2_title / p_rocdsm2 /
                    dsm3_title / p_rocdsm3) +
  plot_layout(heights = c(0.07, 1, 0.07, 1, 0.07, 1), guides = "collect") &
  theme(legend.position = "top")


make_dsm_prplot1 <- function(dsm_name) {
  
  ggplot(pr_curve[DSM == dsm_name], aes(Recall, Precision, colour = CurveGroup)) +
    geom_hline(data = pr_baseline[DSM == dsm_name],
               aes(yintercept = Baseline),
               colour = "grey60",
               linetype = 2,
               inherit.aes = FALSE) +
    geom_path(linewidth = 1.1) +
    # geom_abline(slope = 1, intercept = 0, linetype = 2) +
    geom_text(data = pr_panel_info1[DSM == dsm_name], aes(x = x, y = y, label = PlotLabel, colour = CurveGroup),
              inherit.aes = FALSE, hjust = 0, size = 2.8, fontface = "bold", lineheight = 0.9, show.legend = FALSE) +
    facet_wrap(~ Cancer, ncol = 5, drop = FALSE) +
    scale_colour_manual(values = omicsgroup_cols) +
    # labs(x = "FPR", y = "TPR") +
    theme_bw(base_size = 11) +
    theme(panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.5),
          strip.background = element_rect(fill = "white", colour = "grey40"),
          strip.text = element_text(face = "bold", size = 10),
          axis.title = element_text(face = "bold", size = 12),
          axis.text = element_text(colour = "black"),
          plot.title = element_text(face = "bold", hjust = 0, size = 14),
          legend.position = "none"
    ) +
    labs(# title = dsm_name,
      x = "Recall", y = "Precision", colour = NULL)
}


make_dsm_prplot23 <- function(dsm_name) {
  if (dsm_name == "DSM2") {
    pr_panel_info23 <- pr_panel_info2
  } else {
    pr_panel_info23 <- pr_panel_info3
  }
  
  ggplot(pr_curve[DSM == dsm_name], aes(Recall, Precision, colour = CurveGroup)) +
    geom_hline(data = pr_baseline[DSM == dsm_name],
               aes(yintercept = Baseline),
               colour = "grey60",
               linetype = 2,
               inherit.aes = FALSE) +
    geom_path(linewidth = 1.1) +
    # geom_abline(slope = 1, intercept = 0, linetype = 2) +
    geom_text(data = pr_panel_info23[DSM == dsm_name], aes(x = x, y = y, label = PlotLabel, colour = CurveGroup),
              inherit.aes = FALSE, hjust = 1, size = 2.8, fontface = "bold", lineheight = 0.9, show.legend = FALSE) +
    facet_wrap(~ Cancer, ncol = 5) +
    scale_colour_manual(values = omicsgroup_cols) +
    # labs(x = "FPR", y = "TPR") +
    theme_bw(base_size = 11) +
    theme(panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.5),
          strip.background = element_rect(fill = "white", colour = "grey40"),
          strip.text = element_text(face = "bold", size = 10),
          axis.title = element_text(face = "bold", size = 12),
          axis.text = element_text(colour = "black"),
          plot.title = element_text(face = "bold", hjust = 0, size = 14),
          legend.position = "none"
    ) +
    labs(# title = dsm_name,
      x = "Recall", y = "Precision", colour = NULL)
}

p_prdsm1 <- make_dsm_prplot1("DSM1")
p_prdsm2 <- make_dsm_prplot23("DSM2")
p_prdsm3 <- make_dsm_prplot23("DSM3") 

final_prplot <- (p_prdsm1 / p_prdsm2 / p_prdsm3) 




# 
# 
# catalog_plot <- unique(best_curve_models[, .(CurveGroup, ShortLabel, Omics, Features)])
# 
# catalog_plot %>%
#   gt(groupname_col = "CurveGroup") %>%
#   cols_hide(CurveGroup) %>%
#   cols_label(ShortLabel = "Model") %>%
#   # theme_gt_report(font_size = 16, row_padding = 7) %>%
#   tab_style(style = list(cell_fill(color = "#5B7BE3"),
#                          cell_text(color = "white", weight = "bold")),
#             locations = cells_row_groups(groups = "GEN")) %>%
#   tab_style(style = list(cell_fill(color = "#D97706"),
#                          cell_text(color = "white", weight = "bold")),
#             locations = cells_row_groups(groups = "EPI-informed")) %>%
#   cols_width(ShortLabel ~ px(230),
#              Omics      ~ px(400),
#              Features   ~ px(370)) %>%
#   tab_footnote(
#     footnote = "CP: Canonical pathways; KR: KEGG and Reactome pathways; CRGs: Chromatin Regulatory Genes; ATAC: chromatin accessibility features.",
#     locations = cells_title(groups = "title")
#   )





# order cancers by average gain
cancer_order_curve <- heat_gain[,
                                .(Gain = mean(DeltaPR)),
                                by = Cancer][order(-Gain), Cancer]

heat_gain[, Cancer := factor(Cancer, levels = rev(cancer_order_curve))]

p_heatgain <- ggplot(heat_gain, aes(DSM, Cancer, fill = DeltaPR)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.3f", DeltaPR)), size = 4) +
  # scale_fill_viridis_c(option = "magma", name = expression(Delta*" PR-AUC")) +
  scale_fill_gradientn(colours = c("#FFF7EC", "#FDD49E", "#FDB863", "#D97706"),
                       name = "EPI-informed gain\n(Δ PR-AUC)") +
  labs(x = NULL, y = "Cancer") +
  theme_sl() +
  theme(legend.position = "right")


# winner_map <- best_curve_models[CurveGroup == "EPI-informed", .(Cancer, DSM, ShortLabel, FeatureSpaceTx)]

winner_map <- copy(best_curve_models)
winner_map[, Cancer := factor(Cancer, levels = rev(cancer_order_curve))]

winner_map[, ModelFamily :=
             fifelse(ShortLabel == "NORED", "NORED",
                     fifelse(grepl("MUTEX 1vs1|MUTEX-M|Methyl", ShortLabel), "Methylation",
                             fifelse(grepl("CRGs|ATAC|EPI", ShortLabel), "CRG-based",
                                     fifelse(grepl("Tx|Expr", ShortLabel), "Expression",
                                             fifelse(grepl("CP|KR|PATH", ShortLabel), "Pathway-based",
                                                     "Genomic")))))]

winner_map[, ModelFamily := factor(ModelFamily, levels = c("Genomic", "Expression", "Pathway-based",
                                                           "CRG-based", "Methylation", "NORED"))]

winner_map[, Label := str_wrap(ShortLabel, width = 14)]
winner_map[, Label_long := paste0(Label, "\n", Learner, " (", TotalFeatures, ")")]
winner_map[, LabelL := str_wrap(ShortLabel, width = 22)]
winner_map[, Label_longL := paste0(LabelL, "\n (", TotalFeatures, ")")]
# winner_map[, Label_long2 := str_wrap(Label_long, width = 14)]

# winner_map[, txt_col := ifelse(ModelFamily %in% c("CRG-based", "Methylation", "NORED"), "white", "black")]

family_cols_light <- c(
  "Genomic"       = "#EEF4FC",
  "Expression"    = "#EEF7EC",
  "Pathway-based" = "#FBF6E8",
  "CRG-based"     = "#EAF7FB",
  "Methylation"   = "#F4EDFB",
  "NORED"         = "#FCEEF6"
)

family_cols <- c("Genomic"       = "#9CBFE6",
                 "Expression"    = "#B4D9AE",
                 "Pathway-based" = "#E8DBB1",
                 "CRG-based"     = "#6FBFD3",
                 "Methylation"   = "#BFA4E3",
                 "NORED"         = "#D98AB7")



learner_light_cols <- c(
  EN  = "#D2C1B7",
  RF  = "#C3E3E0",
  XGB = "#E9C6DA"
)

p_bestomics <- ggplot(winner_map, aes(CurveGroup, Cancer, fill = ModelFamily)) +
  geom_tile(aes(fill = ModelFamily, colour = ModelFamily), linewidth = 2) +
  geom_text(aes(label = Label), size = 4) +
  facet_wrap(DSM ~ .) +
  scale_fill_manual(values = family_cols_light, name = "Selected feature family") +
  scale_colour_manual(values = family_cols, name = "Selected feature family") +
  labs(x = NULL) +
  theme_sl()


p_bestomics_learner <- ggplot(winner_map, aes(CurveGroup, Cancer, fill = Learner)) +
  geom_tile(aes(fill = Learner, colour = Learner), linewidth = 2) +
  # geom_tile() +
  geom_text(aes(label = Label_longL), size = 4) +
  facet_wrap(DSM ~ .) +
  scale_fill_manual(values = learner_light_cols, name = "Algorithm") +
  scale_colour_manual(values = learner_cols, name = "Algorithm") +
  # scale_colour_identity() +
  labs(x = NULL) +
  theme_sl()


p_dsmimprove <- ggplot(heat_gain, aes(DSM, DeltaPR, fill = DSM)) +
  geom_violin(alpha = 0.6, color = NA) +
  geom_boxplot(width = 0.12, alpha = 0.8, outlier.shape = NA) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_jitter(width = 0.08, size = 2, alpha = 0.7) +
  # geom_point(position = position_jitter(width = 0.05), size = 2) +
  scale_fill_manual(values = dsm_cols) +
  labs(y = "Δ PR-AUC", x = NULL) +
  theme_sl() +
  theme(legend.position = "none")


((p_heatgain / p_dsmimprove) | p_bestomics) +
  plot_layout(widths = c(1, 1.6)) +
  plot_annotation(tag_levels = "A")  &
  theme(plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0, 1))

save_plot(
  ((p_heatgain / p_dsmimprove) | p_bestomics) +
    plot_layout(widths = c(1, 2.3)) +
    plot_annotation(tag_levels = "A")  &
    theme(plot.tag = element_text(face = "bold", size = 18),
          plot.tag.position = c(0, 1)), width = 17,
  "Fig5_best_parsimonious_models")



## 6. Figure 6 ----
imp_curve <- merge(winner_importance,
                   best_curve_models[, .(Cancer, DSM, FeatureModel, Learner, CurveGroup)],
                   by = c("Cancer", "DSM","FeatureModel", "Learner"))

imp_curve[, unique(CurveGroup), by = .(Cancer, DSM)]
imp_curve[, uniqueN(CurveGroup), by = .(Cancer, DSM)]

imp_curve_model <- imp_curve[,
                             .(Importance = sum(RelImp)),
                             by = .(Cancer, DSM, CurveGroup, ShortLabel, FeatureClassTx)]


imp_curve_model[,
                PctImp := Importance / sum(Importance),
                by = .(Cancer, DSM, CurveGroup, ShortLabel)]


imp_curve_model[, Cancer := factor(Cancer, levels = allGI)]
# missing_imp[, Cancer := factor(Cancer, levels = cancers)]



imp_summary <- imp_curve_model[,
                               .(PctImp = mean(PctImp)),
                               by = .(DSM, CurveGroup, FeatureClassTx)]


p_bestfeatclass <- ggplot(imp_summary, aes(CurveGroup, PctImp, fill = FeatureClassTx)) +
  geom_col(position = "fill", width = 0.85) +
  facet_wrap(~DSM, nrow = 1) +
  scale_fill_manual(values = c(GEN = "#5B7BE3", Tx  = "#2CA25F", EPI = "#F28E2B")) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Feature importance (%)", fill = "Feature class") +
  theme_sl()

imp_epi_summary <- imp_curve_model[CurveGroup == "EPI-informed",
                                   .(PctImp = mean(PctImp)),
                                   by = .(DSM, FeatureClassTx)]

p_classimp <- ggplot(imp_epi_summary, aes(DSM, FeatureClassTx, fill = PctImp)) +
  geom_tile() +
  scale_fill_gradientn(colours = c("#FDD49E", "#FDB863", "#D97706")) +
  labs(x = NULL, y = "Feature class", fill = "Importance") +
  theme_sl() +
  theme(legend.position = "right") 





best_labels <- c(
  "gain_VS_gain" = "MUTEX: Gain-Gain",
  "gain_VS_met" = "MUTEX: Gain-Met",  
  "over_VS_met" = "MUTEX: Over-Met",  
  "loss_VS_met" = "MUTEX: Loss-Met",  
  "over_VS_gain" = "MUTEX: Over-Gain",  
  "under_VS_gain" = "MUTEX: Under-Gain",  
  "gain_VS_under" = "MUTEX: Gain-Under",  
  "under_VS_met" = "MUTEX: Under-Met",  
  "loss_VS_gain" = "MUTEX: Loss-Gain",
  "loss_VS_loss" = "MUTEX: Loss-Loss",  
  "under_VS_under" = "MUTEX: Under-Under",
  "snv_VS_snv" = "MUTEX: Mut-Mut", 
  "ATACseqPANCAN" = "ATAC: PanCan", 
  "loss_VS_under" = "MUTEX: Loss-Under",  
  "met_VS_gain" = "MUTEX: Met-Gain",  
  "snv_VS_gain" = "MUTEX: Mut-Gain",  
  "over_VS_over" = "MUTEX: Over-Over",
  "gain_over_VS_gain" = "MUTEX: Gain+Over-Gain",  
  "under_VS_loss" = "MUTEX: Under-Loss",
  "over_VS_under" = "MUTEX: Over-Under",
  "under_VS_over" = "MUTEX: Under-Over",
  "gain_VS_gain_over" = "MUTEX: Gain-Gain+Over",
  "gain_over_VS_gain_over" = "MUTEX: Gain+Over-Gain+Over")

imp_feat_cols <- c(GEN = "#5B7BE3", Tx  = "#2CA25F", EPI = "#F28E2B")

imp_curve_epi <- imp_curve[CurveGroup == "EPI-informed"]
imp_curve_epi[,
              Weight := RelImp / sum(RelImp),
              by = .(Cancer, DSM, ShortLabel)]

feature_score_epi <- imp_curve_epi[Rank <= 10,
                                   .(TotalImp = sum(Weight)),
                                   by = .(DSM, feature, FeatureClassTx)]

top_imp_epi <- feature_score_epi[order(-TotalImp), head(.SD, 10), by = DSM]
top_imp_epi[, Rank := frank(-TotalImp, ties.method = "first"), by = DSM]
top_imp_epi[, feature_label := fcoalesce(best_labels[feature], feature)]
# top_imp_epi[, feature_ord := reorder_within(feature_label, TotalImp, DSM)]
top_imp_epi[, label_col := ifelse(TotalImp > 0.4, "white", "black")]
top_imp_epi[, feature_label := factor(feature_label, levels = rev(unique(feature_label)))]

feature_order <- top_imp_epi[,
                             .(Overall = max(TotalImp)),
                             by = feature_label][order(Overall)]$feature_label

top_imp_epi[, feature_label := factor(feature_label, levels = feature_order)]
# top_imp_epi[, feature_label_col := paste0("<span style='color:", imp_feat_cols[FeatureClassTx], "'>", feature_label, "</span>")]
top_imp_epi[, feature_label_col := paste0("<span style='color:", imp_feat_cols[FeatureClassTx], "'>■</span> ", feature_label)]




p_imp_epi <- ggplot(top_imp_epi, aes(DSM, feature_label, fill = TotalImp)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.1f", TotalImp), colour = label_col), size = 4) +
  scale_colour_identity() +
  scale_fill_gradientn(colours = c("#FDD49E", "#FDB863", "#D97706")) +
  # scale_fill_viridis_c(option = "magma", begin = 0.15, end = 0.9, name = "Cumulative\nimportance") +
  scale_y_discrete(labels = setNames(top_imp_epi$feature_label_col, top_imp_epi$feature_label)) +
  labs(x = NULL, y = "Feature", fill = "Cumulative\nimportance") +
  theme_sl() +
  theme(legend.position = "right",
        axis.text.y = ggtext::element_markdown())

# feature_levels <- levels(top_imp_epi$feature_label)
# ann_imp[, feature_label := factor(feature_label, levels = feature_levels)]
# top_imp_epi[, feature_label := factor(feature_label, levels = feature_levels)]

# (p_imp_ann | p_imp_epi) +
#   plot_layout(guides = "collect", widths = c(0.02, 1))


feature_freq_epi <- imp_curve_epi[Rank <= 20,
                                  .N,
                                  by = .(DSM, feature, FeatureClassTx)] #[order(-N)]

top_freq_epi <- feature_freq_epi[order(-N), head(.SD, 10), by = DSM]
top_freq_epi[, feature_label := fcoalesce(best_labels[feature], feature)]
# top_freq_epi[, feature_label_col := paste0("<span style='color:", imp_feat_cols[FeatureClassTx], "'>", feature_label, "</span>")]
top_freq_epi[, feature_label_col := paste0("<span style='color:", imp_feat_cols[FeatureClassTx], "'>■</span> ", feature_label)]

feature_order_freq <- top_freq_epi[,
                                   .(Overall = max(N, na.rm = TRUE)),
                                   by = feature_label][order(Overall)]$feature_label

top_freq_epi[, feature_label := factor(feature_label, levels = feature_order_freq)]
top_freq_epi[, label_col := ifelse(N > 7, "white", "black")]



p_freq_epi <- ggplot(top_freq_epi, aes(DSM, feature_label, fill = N)) +
  geom_tile(color = "white") +
  # geom_text(aes(label = N), size = 4) +
  geom_text(aes(label = N, colour = label_col), size = 4) +
  scale_fill_gradientn(colours = c("#FEF6E8", "#F7C97F", "#EEA33E", "#B85C00")) +
  scale_colour_identity() +
  scale_y_discrete(labels = setNames(top_freq_epi$feature_label_col, top_freq_epi$feature_label)) +
  labs(x = NULL, y = "Feature", fill = "Feature\nfrequency") +
  theme_sl() +
  theme(legend.position = "right",
        axis.text.y = ggtext::element_markdown())




### epigenomic gain driven by ####
epi_layers <- data.table(Baseline = c("GEN_nomet", "GEN_nomet", "GEN_nomet", "GEN_nomet", "GEN_nomet"),
                         Model = c("GEN_nomet_DEAmet", "GEN_nomet_MUTEXmet", "GEN_met", "GEN_nomet_CRGS", "GEN_nomet_ATAC"),
                         Layer = c("DEA-Methyl", "MUTEX-Methyl", "Methylation DEA + MUTEX", "CRGs", "ATAC"))


baseline_dt <- summary_dt_noweights[FeatureModel %in% unique(epi_layers$Baseline),
                                    .(Cancer, DSM, Learner, Baseline = FeatureModel, BasePR = PR_AUC_mean)]


epi_dt <- merge(summary_dt_noweights[FeatureModel %in% epi_layers$Model], epi_layers,
                by.x = "FeatureModel", by.y = "Model")


epi_gain <- merge(epi_dt, baseline_dt, by = c("Cancer", "DSM", "Learner", "Baseline"))

epi_gain[, DeltaPR := PR_AUC_mean - BasePR]


epi_gain_summary <- epi_gain[,
                             .(MeanDelta = mean(DeltaPR),
                               MedianDelta = median(DeltaPR),
                               SDDelta = sd(DeltaPR)),
                             by = .(DSM, Layer)]

epi_gain_summary

learner_cols <- c(
  EN  = "#9C755F",
  RF  = "#76B7B2",
  XGB = "#CC79A7"
)



ggplot(
  epi_gain,
  aes(
    Layer,
    DeltaPR,
    colour = Learner,
    group = Learner
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  stat_summary(
    fun = median,
    geom = "line",
    linewidth = 1
  ) +
  stat_summary(
    fun = median,
    geom = "point",
    size = 3
  ) +
  facet_wrap(~DSM) +
  scale_colour_manual(values = learner_cols) +
  theme_sl() +
  labs(
    y = expression(Delta*" PR-AUC"),
    x = NULL,
    colour = "Algorithm"
  )

family_cols2 <- c("ATAC"       = "#C65D3B",
                  "DEA-Methyl"    = "#B34773",
                  "MUTEX-Methyl" = "#957CC7",
                  "CRGs"     = "#6FBFD3",
                  "Methylation DEA + MUTEX"   = "#5A189A")


epi_gain_summary2 <- epi_gain[
  ,
  .(
    MeanDelta = mean(DeltaPR),
    SDDelta = sd(DeltaPR)
  ),
  by = .(
    DSM,
    Layer
  )
]


epi_gain_summary2[
  ,
  Layer := factor(
    Layer,
    levels = c(
      "ATAC",
      "CRGs",
      "DEA-Methyl",
      "MUTEX-Methyl",
      "Methylation DEA + MUTEX"
    )
  )
]

epi_gain_summary2[
  Layer == "Methylation DEA + MUTEX",
  LayerLegend := "DEA + MUTEX Methyl"
]

epi_gain_summary2[
  Layer == "Methylation DEA + MUTEX",
  LayerPlot := "Methyl\nDEA+MUTEX"
]

epi_gain_summary2[
  Layer != "Methylation DEA + MUTEX",
  LayerPlot := Layer
]


epi_gain_summary2[
  ,
  LayerPlot := factor(
    LayerPlot,
    levels = c(
      "ATAC",
      "DEA-Methyl",
      "CRGs",
      "MUTEX-Methyl",
      "Methyl\nDEA+MUTEX"
    )
  )
]


p_epigain <- ggplot(
  epi_gain_summary2,
  aes(
    LayerPlot,
    MeanDelta,
    fill = Layer
  )
) +
  geom_col() +
  geom_errorbar(
    aes(
      ymin = MeanDelta - SDDelta,
      ymax = MeanDelta + SDDelta
    ),
    width = 0.2
  ) +
  scale_colour_identity() +
  # coord_flip() +
  facet_wrap(~DSM) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  scale_fill_manual(values = family_cols2) +
  theme_sl() +
  labs(
    y = ("Δ PR-AUC"),
    x = NULL) +
  labs(tag = "D") +
  theme(plot.tag = element_text(size = 16, face = "bold", family = "sans"))




library(rstatix)

epi_gain[Layer == "Methylation DEA + MUTEX",
         LayerPlot := "Methyl\nDEA+MUTEX"]

epi_gain[Layer != "Methylation DEA + MUTEX",
         LayerPlot := Layer]


epi_stats <- epi_gain[,
                      .(DeltaPR),
                      by = .(DSM, LayerPlot)] %>%
  group_by(DSM) %>%
  pairwise_wilcox_test(DeltaPR ~ LayerPlot, p.adjust.method = "BH")

setDT(epi_stats)
epi_stats_sig <- epi_stats[p.adj < 0.05]
epi_stats_sig

epi_stats_sig <- as.data.table(epi_stats_sig)

epi_stats_sig[,
              y.position := max(epi_gain_summary2$MeanDelta, na.rm = TRUE) +
                seq(0.005, by = 0.005, length.out = .N),
              by = DSM]

library(ggpubr)

p_epigain2 <- p_epigain +
  stat_pvalue_manual(epi_stats_sig, label = "p.adj.signif",
                     xmin = "group1", xmax = "group2", y.position = "y.position", tip.length = 0.01)




(wrap_elements(p_bestfeatclass) / (p_imp_epi | p_freq_epi)) +
  plot_layout(heights = c(1, 1.5)) +
  plot_annotation(tag_levels = "A",
                  theme = theme(plot.tag = element_text(size = 16, face = "bold", family = "sans")))  &
  theme(plot.tag = element_text(face = "bold", size = 16))

((wrap_elements(p_bestfeatclass) / (p_imp_epi | p_freq_epi)) +
    plot_layout(heights = c(1, 1.5)) +
    plot_annotation(tag_levels = "A",
                    theme = theme(plot.tag = element_text(size = 16, face = "bold", family = "sans")))  &
    theme(plot.tag = element_text(face = "bold", size = 16))) / (p_epigain2) +
  plot_layout(nrow = 3, ncol = 1)

save_plot(
  ((wrap_elements(p_bestfeatclass) / (p_imp_epi | p_freq_epi)) +
     plot_layout(heights = c(1, 1.5)) +
     plot_annotation(tag_levels = "A",
                     theme = theme(plot.tag = element_text(size = 16, face = "bold", family = "sans")))  &
     theme(plot.tag = element_text(face = "bold", size = 16))) / (p_epigain2) +
    plot_layout(nrow = 3, ncol = 1, heights = c(1,1.5)), height = 14, width = 18,
  "Fig6_feature_importance")

