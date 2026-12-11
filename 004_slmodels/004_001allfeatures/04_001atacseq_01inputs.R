## 0. Setup, libraries, functions ----
path <- here::here()
path_atacseq <- file.path(path, "ATACdata")

### ... Libraries
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(data.table))

### ... Output directories
fullpath_pancan <- file.path(path_petasan, "atacseq_pancan_outFolder")
fullpath_gi <- file.path(path_petasan, "atacseq_gi_outFolder")

dir.create(fullpath_pancan, recursive = TRUE, showWarnings = FALSE)
dir.create(fullpath_gi, recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(fullpath_pancan)) stop("PANCAN folder not created")
if (!dir.exists(fullpath_gi)) stop("GI folder not created")

### ... Set values
gi_cancertypes <- c("HNSC", "ESCA_AC", "ESCA_SCC", "STAD", "LIHC", "CHOL", "PAAD", "COAD", "READ", "COADREAD")

### ... Setup summary message
message("Run info:")
message("Cancer: PANCAN + GI subset")
message("Feature: ATAC (ARACNe inputs)")

### ... Targets and regulators expression
###       -t: list of regulators. CRGs
###       -e: regulators expression. CRGs
###       -d: targets expression. Other genes





## 1. Loading data ----
### ... 1.1. IDs and metadata ----
###     Gene IDs
matchedIDs <- readRDS(sprintf("%s/002_input_data/datafiles/matchedIDs.rds",path))

###     TCGA barcodes IDs (TCGAv38)
tcga_ids <- read.delim(sprintf("%s/005_atacseq/inputdata/TCGA_identifier_mapping.txt",path)) %>%
  mutate(Sample = str_sub(Case_ID, 1,12), bam_prefix = str_replace_all(bam_prefix, "-", "_"),
         CancerType = str_sub(bam_prefix, 1,4))

### ... 1.2. ATACseq data ----
###     Summary data (including specific ESCA samples)
atac_esca_ac <- fread(sprintf("%s/005_atacseq/inputdata/atac_ids_ESCA_AC.tsv",path))
atac_esca_scc <- fread(sprintf("%s/005_atacseq/inputdata/atac_ids_ESCA_SCC.tsv",path))
atac_summary <- fread(sprintf("%s/005_atacseq/inputdata/ATAC_summary_samples_pancan.tsv",path)) %>%
  filter(Sample.Condition == "Filtered") # %>% select(Cancer.Type, Samples) %>% unique.data.frame()

###     Mapped peaks-Gene IDs
atacseq_peaks <- readxl::read_xlsx(sprintf("%s/005_atacseq/inputdata/aav1898_data_s2.xlsx",path), skip = 22, na = "NA") %>%
  dplyr::rename("Gene_Symbol" = "Gene Symbol") %>% setDT()

### ... 1.3. ARACne input data ----
###     -t: candidate regulator genes (CRGs)
hs_crgs <- readRDS(sprintf("%s/002_input_data/crgs_dec22.rds",path))
hs_crgs <- unique(hs_crgs$ENSEMBL)

###     -d: targets (pancan log2 normalized ATACseq expression data)
###         ATAC-seq Counts Matrices: https://gdc.cancer.gov/about-data/publications/ATACseq-AWG
###         Normalized ATAC-seq insertion counts within the pan-cancer peak set
atac_log2norm <- readRDS(sprintf("%s/005_atacseq/inputdata/TCGA-ATAC_PanCan_Log2Norm_Counts.rds",path))[,-c(1:3,5:7)]
setDT(atac_log2norm)
names(atac_log2norm)[names(atac_log2norm) == 'name'] <- 'ENSEMBL'

###     -e: regulators (CRGs expression from pancan samples)
###         RNA (Final): https://gdc.cancer.gov/about-data/publications/pancanatlas
expr_pancan <- fread(sprintf("%s/005_atacseq/inputdata/EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv",path), header = TRUE)



## 2. Preparing data ----
### ... 2.1. -e: Expression processing (-e) ----
###     Map symbols to ENSEMBL IDs
ensemblIDs <- matchedIDs %>% ungroup() %>% dplyr::select(-entrez) %>% unique.data.frame() %>% setDT()

setDT(matchedIDs)
matchedIDs <- matchedIDs[, lapply(.SD, as.character)]

###     Replace Symbol by ENSEMBL IDs
expr_pancan[, c("Symbol", "entrez") := tstrsplit(gene_id, "|", fixed = TRUE)][, gene_id := NULL][]
expr_pancan <- ensemblIDs[expr_pancan, on = list(Symbol=Symbol)]
expr_pancan <- matchedIDs[expr_pancan, on = list(entrez=entrez), allow.cartesian = TRUE]
expr_pancan <- expr_pancan %>% mutate(ENSEMBL = coalesce(Gene,i.Gene))
expr_pancan <- expr_pancan[complete.cases(expr_pancan[, 'ENSEMBL'])]
expr_pancan <- expr_pancan[, .SD, .SDcols = -c("Gene", "Symbol", "entrez", "i.Gene", "i.Symbol")]

###     Select primary samples
primary_samples <- names(expr_pancan)[(str_sub(names(expr_pancan), 14, 15) == "01") == TRUE] %>% data.frame() %>%
  mutate(rankbarcode = rank(.), Sample = str_sub((.), 1, 12)) %>% group_by(Sample) %>% mutate(ranksample = rank(.)) %>%
  ungroup() %>% filter(ranksample == 1) %>% pull(".")

expr_pancan <- expr_pancan[, .SD, .SDcols = c("ENSEMBL", primary_samples)]
names(expr_pancan) <- str_sub(names(expr_pancan), 1, 12)
expr_pancan <- expr_pancan[order(ENSEMBL)]

###     Subset CRGs: -e
expr_pancan_crgs <- expr_pancan[ENSEMBL %in% hs_crgs, ]


### ... 2.2. ATAC processing (-d) ----
###     One value per sample: calculate max value per Peak
mapped <- tcga_ids$Sample[match(names(atac_log2norm[,-1]), tcga_ids$bam_prefix)]
if (any(is.na(mapped))) warning("Some ATAC samples could not be mapped")
names(atac_log2norm)[-1] <- mapped

atac_log2norm <- melt(atac_log2norm, id.vars = "ENSEMBL", value.name = "ATAC_log2norm", variable.name = "Sample")
atac_log2norm <- atac_log2norm[, .(atac_signal = max(ATAC_log2norm, na.rm=T)), by = .(ENSEMBL, Sample)]

###     Targets expression: -d
atac_log2norm <- dcast(atac_log2norm, ENSEMBL ~ Sample, value.var = "atac_signal")
atac_log2norm <- atac_log2norm[order(ENSEMBL)]

### ... 2.3. Sample annotations ----
###     Combine ESCA subtypes
atac_summary <- atac_summary %>%
  rbind(atac_summary %>% filter(Cancer.Type == "ESCA") %>%
          mutate(Cancer.Type = "ESCA_AC", Samples = nrow(atac_esca_ac), Patients = nrow(atac_esca_ac),
                 Primary = nrow(tcga_ids %>% filter(Sample %in% atac_esca_ac$`Case ID`)))) %>%
  rbind(atac_summary %>% filter(Cancer.Type == "ESCA") %>% 
          mutate(Cancer.Type = "ESCA_SCC", Samples = nrow(atac_esca_scc), Patients = nrow(atac_esca_scc),
                 Primary = nrow(tcga_ids %>% filter(Sample %in% atac_esca_scc$`Case ID`))))

atac_summary_gi <- atac_summary %>% filter(Cancer.Type %in% gi_cancertypes)

gi_ids <- tcga_ids %>% 
  mutate(CancerType = case_when(CancerType == "ESCA" & Sample %in% atac_esca_ac$`Case ID` ~ "ESCA_AC",
                                CancerType == "ESCA" & Sample %in% atac_esca_scc$`Case ID` ~ "ESCA_SCC",
                                .default = CancerType)) %>%
  filter(CancerType %in% gi_cancertypes)

rm(atac_esca_ac, atac_esca_scc)
gc()

### ... 2.4. Peak-ENSEMBL mapped IDs ----
atacseq_peaks <- atacseq_peaks[, .SD, .SDcols = c("Peak_Name", "Gene_Symbol")]
atacseq_peaks <- ensemblIDs[atacseq_peaks, on = list(Symbol=Gene_Symbol), allow.cartesian = TRUE]
atacseq_peaks <- atacseq_peaks[complete.cases(atacseq_peaks[, 'Gene'])]

### ... 2.5. Matched samples between -e and -d ----
cols_pancan <- intersect(colnames(atac_log2norm), colnames(expr_pancan_crgs))
pancan_common_samples <- setdiff(cols_pancan, "ENSEMBL")
gi_common_samples <- pancan_common_samples[pancan_common_samples %in% gi_ids$Sample]

cols_pancan <- c("ENSEMBL", pancan_common_samples)
cols_gi <- c("ENSEMBL", gi_common_samples)




## 3. Saving data ----
### ... -t: list of regulators. CRGs
write.table(expr_pancan_crgs[, ..cols_pancan]$ENSEMBL, file.path(fullpath_pancan, "crgs_pancan.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

write.table(expr_pancan_crgs[, ..cols_gi]$ENSEMBL, file.path(fullpath_gi, "crgs_gi.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)


### ... -e: regulators expression. CRGs
write.table(expr_pancan_crgs[, ..cols_pancan], file.path(fullpath_pancan, "expr_crgs_pancan.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

write.table(expr_pancan_crgs[, ..cols_gi], file.path(fullpath_gi, "expr_crgs_gi.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

### ... -d: targets expression. Non-CRGs
write.table(atac_log2norm[, ..cols_pancan], file.path(fullpath_pancan, "atac_log2norm_pancan.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

write.table(atac_log2norm[, ..cols_gi], file.path(fullpath_gi, "atac_log2norm_gi.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

message("Now run ARACNE: 04_001atacseq_02aracne.sh")
