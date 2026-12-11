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
suppressPackageStartupMessages(library(cowplot))

### ... Output directories
fullpath <- file.path(path, "004_slmodels", cancer_type, "02_dsmfeatures")

### ... Set values
set.seed(200)
dsm_palette <- c(DSM1  = "#3F51B5", DSM2  = "#6F86C9", DSM3  = "#232C6B", train = "#EED39A")
status_levels <- c("train", "DSM1", "DSM3", "DSM2")
# status_levels <- c("DSM1", "DSM2", "DSM3", "train")

### ... Setup summary message
message(sprintf("Plotting DSM splits for %s%s", cancer_type, ifelse(useSR, " [SR]", "")))





## 1. Loading data ----
dsmsplits <- readRDS(file.path(fullpath, paste0("DSMsplits_", includeSR, cancer_type, ".rds")))

## 2. Preparing data ----
legend_dt <- data.frame(Status = factor(c("DSM1", "DSM2", "DSM3", "train"), levels = c("DSM1", "DSM2", "DSM3", "train")),
                        x = 1, y = 1)

### ... 2.1. DSM1 ----
dsm1_base <- rbindlist(lapply(1:5, function(i) {
  col <- paste0("DSM1_CV", i)
  tmp <- dsmsplits[, .(Count = .N), by = get(col)]
  setnames(tmp, "get", "DSM1")
  tmp[, CV := factor(i)]
  tmp
}))

# Compute proportions and one-line labels
dsm1_plot_dt <- copy(dsm1_base)
dsm1_plot_dt[, Fraction := Count / sum(Count), by = CV]
dsm1_plot_dt[, Percent := sprintf("%.1f%%", 100 * Fraction)]
dsm1_plot_dt[, Label := paste0(Count, " (", Percent, ")")]
# dsm1_plot_dt[, Status := factor(DSM1, levels = status_levels)]
dsm1_plot_dt[, Status := factor(DSM1, levels = c("train", "DSM1"))]
setorder(dsm1_plot_dt, CV, Status)

dsm1_plot_dt[, Label := sprintf("%d (%.1f%%)", Count, 100 * Fraction)]
dsm1_plot_dt[, label_y := cumsum(Fraction) - Fraction / 2, by = CV]

### ... 2.2. DSM2/3 ----
dsm23_base <- rbindlist(lapply(1:5, function(i) {
  col <- paste0("DSM23_CV", i)
  tmp <- dsmsplits[, .(Count = .N), by = get(col)]
  setnames(tmp, "get", "DSM23")
  tmp[, CV := factor(i)]
  tmp
}))

dsm_plot_dt <- copy(dsm23_base)
dsm_plot_dt[, Fraction := Count / sum(Count), by = CV]
dsm_plot_dt[, Percent := sprintf("%.1f%%", 100 * Fraction)]
dsm_plot_dt[, Label := paste0(Count, " (", Percent, ")")]
# dsm_plot_dt[, Status := factor(DSM23, levels = status_levels)]
dsm_plot_dt[, Status := factor(DSM23, levels = c("train", "DSM3", "DSM2"))]
setorder(dsm_plot_dt, CV, Status)

dsm_plot_dt[, Label := sprintf("%d (%.1f%%)", Count, 100 * Fraction)]
dsm_plot_dt[, label_y := cumsum(Fraction) - Fraction / 2, by = CV]

## 3. Plotting ----
shared_fill <- scale_fill_manual(values = dsm_palette, limits = status_levels, breaks = status_levels, drop = FALSE,
                                 guide = guide_legend(override.aes = list(fill = dsm_palette[status_levels])))

theme_all_text <- theme(plot.title = element_text(size = 22, face = "bold"),
                        axis.title = element_text(size = 18),
                        axis.text = element_text(size = 15),
                        legend.title = element_text(size = 18),
                        legend.text  = element_text(size = 15))

legend_plot <- ggplot(legend_dt, aes(x, y, fill = Status)) +
  geom_col() +
  scale_fill_manual(values = dsm_palette) +
  guides(fill = guide_legend(title = "Data split")) +
  theme_void() +
  theme(legend.position = "right",
        legend.title = element_text(size = 10),
        legend.text  = element_text(size = 8))

shared_legend <- get_legend(legend_plot)

p1 <- ggplot(dsm1_plot_dt, aes(x = CV, y = Fraction, fill = Status)) +
  geom_bar(stat = "identity", position = position_fill(reverse = TRUE),
           color = "white", linewidth = 0.2) +
  shared_fill +
  theme_minimal() +
  labs(y = "Proportion", x = "CV", fill = "Data split") +
  theme(axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        legend.position = "none") +
  geom_text(data = subset(dsm1_plot_dt, Status != "train"),
            aes(y = label_y, label = Label),
            color = "white", size = 5) +
  geom_text(data = subset(dsm1_plot_dt, Status == "train"),
            aes(y = label_y, label = Label),
            color = "black", size = 5)

p2 <- ggplot(dsm_plot_dt, aes(x = CV, y = Fraction, fill = Status)) +
  geom_bar(stat = "identity", position = position_fill(reverse = TRUE),
           color = "white", linewidth = 0.1) +
  shared_fill +
  theme_minimal() +
  labs(y = "Proportion", x = "CV", fill = "Data split") +    
  theme(axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        legend.position = "none") +
  geom_text(data = subset(dsm_plot_dt, Status != "train"),
            aes(y = label_y, label = Label),
            color = "white", size = 5) +
  geom_text(data = subset(dsm_plot_dt, Status == "train"),
            aes(y = label_y, label = Label),
            color = "black", size = 5)

p3 <- ((p2/p1) | shared_legend) + plot_layout(widths  = c(8, 1), heights = c(2, 1))


## 4. Poster preparation -----
# legend_dt <- data.frame(Status = factor(c("train", "DSM1", "DSM3", "DSM2"),
#                                         levels = c("train", "DSM1", "DSM3", "DSM2")),
#                         x = 1, y = 1)

### ... 4.1. DSM1 ----
# Compute proportions and one-line labels
dsm1_plot_dt_post <- copy(dsm1_base)
dsm1_plot_dt_post[, Status := factor(DSM1, levels = c("train", "DSM1"))]
setorder(dsm1_plot_dt_post, CV, Status)

dsm1_plot_dt_post[, Fraction := Count / sum(Count), by = CV]
dsm1_plot_dt_post[, label_y := cumsum(Fraction) - Fraction / 2, by = CV]
dsm1_plot_dt_post[, Percent := sprintf("%.1f%%", 100 * Fraction)]
# dsm1_plot_dt[, Status := factor(Status, levels = status_levels)]



### ... 2.2. DSM2/3 ----
dsm_plot_dt_post <- copy(dsm23_base)
dsm_plot_dt_post[, Status := factor(DSM23, levels = c("train", "DSM3", "DSM2"))]
setorder(dsm_plot_dt_post, CV, Status)

dsm_plot_dt_post[, Fraction := Count / sum(Count), by = CV]
dsm_plot_dt_post[, label_y := cumsum(Fraction) - Fraction / 2, by = CV]
dsm_plot_dt_post[, Percent := sprintf("%.1f%%", 100 * Fraction)]
# dsm_plot_dt[, Status := factor(Status, levels = status_levels)]

## 5. Plotting POSTER version ----
p1 <- ggplot(dsm1_plot_dt_post, aes(x = CV, y = Fraction, fill = Status)) +
  geom_bar(stat = "identity", position = position_fill(reverse = TRUE),
           color = "white", linewidth = 0.2) +
  shared_fill +
  theme_minimal() +
  labs(y = "Proportion", x = "CV", fill = "Data split") +
  theme(axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        legend.position = "none") +
  geom_text(data = subset(dsm1_plot_dt_post, Status != "train"),
            aes(y = label_y, label = Percent),
            color = "white", size = 5) +
  geom_text(data = subset(dsm1_plot_dt_post, Status == "train"),
            aes(y = label_y, label = Percent),
            color = "black", size = 5)

p2 <- ggplot(dsm_plot_dt_post, aes(x = CV, y = Fraction, fill = Status)) +
  geom_bar(stat = "identity", position = position_fill(reverse = TRUE),
           color = "white", linewidth = 0.1) +
  shared_fill +
  theme_minimal() +
  labs(y = "Proportion", x = "CV", fill = "Data split") +    
  theme(axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        legend.position = "none") +
  geom_text(data = subset(dsm_plot_dt_post, Status != "train"),
            aes(y = label_y, label = Percent),
            color = "white", size = 5) +
  geom_text(data = subset(dsm_plot_dt_post, Status == "train"),
            aes(y = label_y, label = Percent),
            color = "black", size = 5)

p4A <- (p2/p1) + plot_layout(heights = c(1, 1))
p4 <- ((p4A) | shared_legend) + plot_layout(widths  = c(8, 1))


## Plot only CV1 for DSM1 and DSM23
dsm1_plot_dt_cv1 <- dsm1_plot_dt_post %>% filter(CV == 1)
dsm_plot_dt_cv1 <- dsm_plot_dt_post %>% filter(CV == 1)

p_dsm1 <- ggplot(dsm1_plot_dt_cv1, aes(x = "DSM1", y = Fraction, fill = Status)) +
  geom_bar(stat = "identity", position = position_fill(reverse = TRUE),
           color = "white", linewidth = 0.1) +
  shared_fill +
  geom_text(aes(y = label_y, label = Percent),
            color = ifelse(dsm1_plot_dt_cv1$Status == "train", "black", "white"),
            size = 5) +
  theme_minimal() +
  labs(x = NULL, y = "Proportion") +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none")

p_dsm23 <- ggplot(dsm_plot_dt_cv1, aes(x = "DSM2/3", y = Fraction, fill = Status)) +
  geom_bar(stat = "identity", position = position_fill(reverse = TRUE),
           color = "white", linewidth = 0.1) +  shared_fill +
  geom_text(aes(y = label_y, label = Percent),
            color = ifelse(dsm_plot_dt_cv1$Status == "train", "black", "white"),
            size = 5) +
  theme_minimal() +
  labs(x = NULL, y = NULL) +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none")


p5 <- (p_dsm1 | p_dsm23 | shared_legend) +
  plot_layout(widths = c(3, 3, 1))






## 6. Saving data ----
saveRDS(p3, file.path(fullpath, paste0("plot_totalDSMsplits_", includeSR, cancer_type, ".rds")))
saveRDS(p4, file.path(fullpath, paste0("plot_percDSMsplits_", includeSR, cancer_type, ".rds")))
saveRDS(p5, file.path(fullpath, paste0("posterplot_DSMsplits_", includeSR, cancer_type, ".rds")))

## 7. Clean environment ----
gc()

