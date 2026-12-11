## 0. Setup, libraries, functions ----
### ... Variables
args <- commandArgs(trailingOnly = T)
cancer_type <- args[1]
path <- here::here()

### ... Libraries
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(kableExtra))
suppressPackageStartupMessages(library(knitr))

### ... Creating specific directory
if (!file.exists(sprintf("%s/002_input_data/%s/Methylation",path,cancer_type))){
  dir.create(sprintf("%s/002_input_data/%s/Methylation",path,cancer_type))}
met_exists <- file.exists(sprintf("%s/001_preprocessed_data/%s/Methylation/sample_table_%s.tsv",path,cancer_type,cancer_type))
if(!met_exists) {
  message("No normal methylation data, AKA no methylation data.")
  quit(save = "no", status = 0)
}

### ... Functions
### ... Negate in function
"%!in%" <- Negate("%in%")

### ... Mode function
Mode <- function(x) {
  freq_table <- table(x)
  max_freq <- max(freq_table)
  modes <- names(freq_table[freq_table == max_freq])
  if(length(modes) > 1) return("Tie") else return(modes)
}

### ... Function to plot CpG DMA
plot_cpg_DMA <- function(cpg,cpg_info){
  cpg_df <- data.frame(CpG=c(normal_b_imputed[cpg,],primary_b_imputed[cpg,]),
                       Patients=c(rep("NORMAL",ncol(normal_b_imputed)),rep("TUMORAL",ncol(primary_b_imputed))))
  plot <-
    ggplot(cpg_df,aes(x=factor(Patients),y=CpG))+
    geom_boxplot()+geom_jitter(alpha=.2,color=ifelse(cpg_info$DMA!="No_DM","darkred","black"))+
    theme_bw()+
    labs(y = cpg,x="",
           subtitle = paste0("CGI: ", cpg_info$CGIposition,
                             "\nM(N) - M(P): ",cpg_info$Mean_N - cpg_info$Mean_P,
                             "\nDMA: ",cpg_info$DMA))+
    geom_hline(yintercept=0.3,color="darkgrey",linetype="dashed")+
    geom_text(x=0.7,y=0.32,label=sprintf("%s (%s)",round(cpg_info$N_over03_N),round(cpg_info$PC_over03_N)),size=3)+
    geom_text(x=0.7,y=0.28,label=sprintf("%s (%s)",round(cpg_info$N_under03_N),round(cpg_info$PC_under03_N)),size=3)+
    geom_text(x=2.3,y=0.32,label=sprintf("%s (%s)",round(cpg_info$N_over03_P),round(cpg_info$PC_over03_P)),size=3)+
    geom_text(x=2.3,y=0.28,label=sprintf("%s (%s)",round(cpg_info$N_under03_P),round(cpg_info$PC_under03_P)),size=3)+
    scale_x_discrete(breaks=c("NORMAL","TUMORAL"),
                     labels=c(paste0("NORMAL\nMean: ",round(cpg_info$Mean_N,2),
                                     "\nMedian: ",round(cpg_info$Median_N,2),
                                     "\nSD: ",round(cpg_info$SD_N,2)),
                              paste0("TUMORAL\nMean: ",round(cpg_info$Mean_P,2),
                                     "\nMedian: ",round(cpg_info$Median_P,2),
                                     "\nSD: ",round(cpg_info$SD_P,2))))
  return(plot)
}
# plot_cpg_DMA(cpg,cpg_gene_pairs[probeID == cpg])

### ... Function to visualize gene - CpG eQTM 
plot_pair_eQTM <- function(cpg,gene){
  patients <- intersect(colnames(tpms),colnames(primary_b_imputed))
  pair_info <- cpg_gene_pairs[probeID == cpg & ensembl_gene_id == gene]
  plot <- ggplot(data.table(met = primary_b_imputed[cpg,patients],
                            genexp=tpms[gene,patients]),
                 aes(x=met,y=genexp))+
    geom_point(color=ifelse(pair_info$eQTM_FDR<.05,"darkgreen","black"),alpha=.5)+
    theme_bw()+
    labs(x=cpg,y=gene,
         subtitle=sprintf("eQTM = %s\nPval = %s\nQval = %s",
                          round(pair_info$eQTM_estimate,4),round(pair_info$eQTM_pval,4),round(pair_info$eQTM_FDR,4)))
  return(plot)
}
# plot_pair_eQTM(cpg,gene)

### ... Function to plot CpGs and DMA in respect to CGI and TSS
plot_gene_tss <- function(gene){
  gene_info <- cpg_gene_pairs[ensembl_gene_id==gene]
  cgi_pos_table <- gene_info %>% 
    group_by(CGIposition) %>% 
    summarise(x1 = min(distToTSS),
              x2 = max(distToTSS),
              f = unique(CGIposition))
  cgi_colors <- structure(c("#48cfe2","#3ef600","#eeaf3b","#a9fdf5","#eeaf3b","#a9fdf5"),
                          names=c("Sea_Shore (NA)","Island","S_Shore","N_Shelf","N_Shore","S_Shelf"))
  plot <-
    ggplot()+
    geom_point(data=gene_info,shape=21,
               aes(x=distToTSS,y=eQTM_estimate,fill=DMA,color=eQTM_FDR<.05))+
    theme_bw()+
    scale_color_manual(breaks=c("TRUE","FALSE"),values=c("black","white"))+
    scale_fill_manual(breaks=c("Tumor_hypo","Tumor_hyper","No_DM"),values=c("salmon","skyblue","darkgrey"))+
    ggnewscale::new_scale_fill()+
    geom_hline(yintercept = 0,color="darkgrey",linetype="dashed")+geom_vline(xintercept = 0,color="darkgrey",linetype="dashed")+
    geom_rect(
      data=cgi_pos_table,
      aes(xmin=x1-5,xmax=x2+5,
          ymin=-0.01,ymax=+0.01,
          fill=f))+
    scale_fill_manual(values=cgi_colors)+labs(title=gene)+
    theme(legend.position="none")
  return(plot)
}
# plot_gene_tss(gene)

gene_processed <- function(gene){
  gene_ma <- methylation_analysis[ensembl_gene_id == gene]
  table <- kable(t(gene_ma))  %>%
    kable_styling(bootstrap_options = "striped", full_width = F)
  return(table)
}
# gene_processed(gene)

### ... Function to visualize entire gene 
full_gene_exploration <- function(gene,ncol){
  pairs <- cpg_gene_pairs[ensembl_gene_id == gene]
  island <- plot_gene_tss(gene)
  table <- gene_processed(gene)
  cpg_eqtm_plots <- lapply(pairs$probeID,function(c) list(plot_pair_eQTM(c,gene),plot_cpg_DMA(c,pairs[probeID == c])))
  cpg_eqtm_plots[[length(cpg_eqtm_plots)+1]] <- list(island)
  bigplot <- gridExtra::grid.arrange(grobs = unlist(cpg_eqtm_plots,recursive=F),
                                     ncol = ncol,
                                     top = gene)
  return(bigplot)
}
# full_gene_exploration(gene,10)





## 1. Loading data ----
### ... CpG-Gene pairs, Primary and Normal imputed beta-values, Primary samples normalized TPMs, and gene and sample tables
cpg_gene_pairs <- fread(sprintf("%s/001_preprocessed_data/%s/Methylation/met_pairs_annotated_%s.tsv",path,cancer_type,cancer_type))
gene_table <- as.data.table(fread(sprintf("%s/002_input_data/%s/main_gene_table_%s.tsv",path,cancer_type,cancer_type)))
sample_table <- as.data.table(fread(sprintf("%s/002_input_data/%s/main_sample_table_%s.tsv",path,cancer_type,cancer_type)))

normal_b_imputed <- as.matrix(fread(
  sprintf("%s/001_preprocessed_data/%s/Methylation/met_impB_normal_%s.tsv",path,cancer_type,cancer_type)) %>%
    tibble::column_to_rownames("V1"))

primary_b_imputed <- as.matrix(fread(
  sprintf("%s/001_preprocessed_data/%s/Methylation/met_impB_primary_%s.tsv",path,cancer_type,cancer_type)) %>%
    tibble::column_to_rownames("V1"))

tpms <- as.matrix(fread(
  sprintf("%s/001_preprocessed_data/%s/Expression/expr_normtpms_primary_%s.tsv",path,cancer_type,cancer_type)) %>%
    tibble::column_to_rownames("V1"))

suppl_table <- read.delim(sprintf("%s/001_preprocessed_data/from_papers/GIAC_patients-with-CIMP-info.tsv",path))



## 2. Preparing data ----
### ... Computing per gene (No Differentially Methylated will be WT)
all_genes_table <- cpg_gene_pairs %>%
  group_by(ensembl_gene_id) %>%
  summarise(All_associated_CpGs = paste0(probeID,collapse=", "),
            Any_DM_CpG = any(DMA != "No_DM"),
            No_DM_CpG = all(DMA == "No_DM"),
            Any_sig_eQTM = any(eQTM_FDR <= .05),
            No_sig_eQTM = all(eQTM_FDR > .05)) %>%
  as.data.table()

# wt_list_genes <- all_genes_table$ensembl_gene_id
# 
# ### ... Creating final binary matrix
# bm <- matrix(nrow = nrow(all_genes_table),
#              ncol = ncol(primary_b_imputed),
#              dimnames = list(all_genes_table$ensembl_gene_id,
#                              colnames(primary_b_imputed)))



## 3. Modifying data ----
### ... CpG - Gene pairs with Differentially Methylated CpGs
eligible_pairs <- cpg_gene_pairs[DMA != "No_DM"]

### ... CpG - Gene pairs with CpG methylation associated to gene expression
eligible_pairs <- eligible_pairs[eQTM_FDR <= .05]

### ... WT genes (CpGs with data but not differentially methylated compared to normal)
wt_genes <- unique(cpg_gene_pairs[DMA == "No_DM" | eQTM_FDR > .05]$ensembl_gene_id)
wt_genes <- wt_genes[wt_genes %!in% eligible_pairs$ensembl_gene_id]
# any(wt_genes %in% eligible_pairs$ensembl_gene_id)

### ... Computing main gene methylation analysis table
methylation_analysis <- eligible_pairs %>%
  group_by(ensembl_gene_id) %>%
  summarise(Eligible_CpGs = paste0(probeID, collapse=", "),
            N_Eligible_CpGs = n_distinct(probeID),
            Sum_CpG_DMA = case_when(all(DMA == "Tumor_hyper") ~ "Tumor_hyper",
                                    all(DMA == "Tumor_hypo") ~ "Tumor_hypo",
                                    TRUE ~ "Mixed_DM"),
            Sum_pair_eQTM = case_when(all(eQTM_estimate > 0) ~ "Positive_eQTM",
                                      all(eQTM_estimate < 0) ~ "Negative_eQTM",
                                      TRUE ~ "Mixed_eQTM"),
            Main_CpG_location = Mode(CGIposition),
            CGI_Closer_TSS = case_when(
              Main_CpG_location != "Tie" ~ NA,
              Main_CpG_location == "Tie" ~ CGIposition[which.min(abs(distToTSS))]),
            Suggested_Mechanism = case_when(
              Sum_CpG_DMA == "Tumor_hyper" & Sum_pair_eQTM == "Negative_eQTM" ~ "Epigenetic silencing (tumor)",
              Sum_CpG_DMA == "Tumor_hypo" & Sum_pair_eQTM == "Negative_eQTM" ~ "Epigenetic activating (normal)",
              Sum_CpG_DMA == "Tumor_hyper" & Sum_pair_eQTM == "Positive_eQTM" ~ "Epigenetic activating (tumor)",
              Sum_CpG_DMA == "Tumor_hypo" & Sum_pair_eQTM == "Positive_eQTM" ~ "Epigenetic silencing (normal)",
              Sum_CpG_DMA == "Mixed_DM" & Sum_pair_eQTM == "Mixed_eQTM" & all(eQTM_estimate[DMA == "Tumor_hypo"] < 0) & 
                all(eQTM_estimate[DMA == "Tumor_hyper"] > 0) ~ "Epigenetic activating (tumor) / Epigenetic activating (normal)",
              Sum_CpG_DMA == "Mixed_DM" & Sum_pair_eQTM == "Mixed_eQTM" & all(eQTM_estimate[DMA == "Tumor_hypo"] > 0) & 
                all(eQTM_estimate[DMA == "Tumor_hyper"] < 0) ~ "Epigenetic silencing (tumor) / Epigenetic silencing (normal)",
              TRUE ~ "Confusing"),
            Subset_Suggested_Mechanism = case_when(
              Suggested_Mechanism == "Confusing" & Main_CpG_location == "Tie" & 
                all(DMA[CGIposition == CGI_Closer_TSS] == "Tumor_hyper") & 
                all(eQTM_estimate[CGIposition == CGI_Closer_TSS] > 0) ~ "Epigenetic activating (tumor)", 
              Suggested_Mechanism == "Confusing" & Main_CpG_location == "Tie" & 
                all(DMA[CGIposition == CGI_Closer_TSS] == "Tumor_hyper") & 
                all(eQTM_estimate[CGIposition == CGI_Closer_TSS] < 0) ~ "Epigenetic silencing (tumor)", 
              Suggested_Mechanism == "Confusing" & Main_CpG_location == "Tie" & 
                all(DMA[CGIposition == CGI_Closer_TSS] == "Tumor_hypo") & 
                all(eQTM_estimate[CGIposition == CGI_Closer_TSS] > 0) ~ "Epigenetic silencing (normal)", 
              Suggested_Mechanism == "Confusing" & Main_CpG_location == "Tie" & 
                all(DMA[CGIposition == CGI_Closer_TSS] == "Tumor_hypo") & 
                all(eQTM_estimate[CGIposition == CGI_Closer_TSS] < 0) ~ "Epigenetic activating (normal)", 
              Suggested_Mechanism == "Confusing" & Main_CpG_location == "Tie" & 
                all(eQTM_estimate[DMA[CGIposition == CGI_Closer_TSS] == "Tumor_hyper"] > 0) & 
                all(eQTM_estimate[DMA[CGIposition == CGI_Closer_TSS] == "Tumor_hypo"] < 0) ~ "Epigenetic activating (tumor) / Epigenetic activating (normal)",
              Suggested_Mechanism == "Confusing" & Main_CpG_location == "Tie" & 
                all(eQTM_estimate[DMA[CGIposition == CGI_Closer_TSS] == "Tumor_hyper"] < 0) & 
                all(eQTM_estimate[DMA[CGIposition == CGI_Closer_TSS] == "Tumor_hypo"] > 0) ~ "Epigenetic silencing (tumor) / Epigenetic silencing (normal)",
              TRUE ~ NA),
            Subset_CpGs = case_when(
              ! is.na(Subset_Suggested_Mechanism) ~ paste0(probeID[CGIposition == CGI_Closer_TSS], collapse=", "), 
              TRUE ~ NA),
            Subset_Sum_CpG_DMA = case_when(
              !is.na(Subset_CpGs) & all(DMA[probeID %in% probeID[CGIposition == CGI_Closer_TSS]] == "Tumor_hyper") ~ "Tumor_hyper",
              !is.na(Subset_CpGs) & all(DMA[probeID %in% probeID[CGIposition == CGI_Closer_TSS]] == "Tumor_hypo") ~ "Tumor_hypo",
              !is.na(Subset_CpGs) ~ "Mixed_DM"),
            Subset_Sum_pair_eQTM = case_when(
              !is.na(Subset_CpGs) & all(eQTM_estimate[probeID %in% probeID[CGIposition == CGI_Closer_TSS]] > 0) ~ "Positive_eQTM",
              !is.na(Subset_CpGs) & all(eQTM_estimate[probeID %in% probeID[CGIposition == CGI_Closer_TSS]] < 0) ~ "Negative_eQTM",
              !is.na(Subset_CpGs) ~ "Mixed_eQTM",
              TRUE ~ NA)) %>%
  as.data.table()

### ... Checking that the "weird" subset gene - cpg pairs are correctly assigned
check <- cpg_gene_pairs[DMA != "No_DM" & eQTM_FDR <.05 & ensembl_gene_id %in% 
                          methylation_analysis[!is.na(Subset_CpGs)]$ensembl_gene_id][,.(ensembl_gene_id,probeID,DMA,eQTM_estimate,CGIposition,distToTSS)] 
check$CGI_closer_TSS <- methylation_analysis$CGI_Closer_TSS[match(check$ensembl_gene_id,methylation_analysis$ensembl_gene_id)]
check <- check %>% group_by(ensembl_gene_id,CGIposition) %>% summarise(Dif_DMA = length(unique(DMA)) > 1,
                                                                       Dif_Dir = ! (all(eQTM_estimate < 0) | all(eQTM_estimate > 0)),
                                                                       Selected_CGI = unique(CGI_closer_TSS) == unique(CGIposition)) %>%
  as.data.table()

### ... Selected genes with different DMA cpgs in the selected CGI should have "Mixed_DM" in Subset_Sum_CpG_DMA column
if (! all(check[Dif_DMA == T & Selected_CGI == T]$ensembl_gene_id %in% 
          methylation_analysis[!is.na(Subset_Suggested_Mechanism) & Subset_Sum_CpG_DMA == "Mixed_DM"]$ensembl_gene_id)) stop("\nProblem with weird pairs.")
if (! all(check[Dif_Dir == T & Selected_CGI == T]$ensembl_gene_id %in% 
          methylation_analysis[!is.na(Subset_Suggested_Mechanism) & Subset_Sum_pair_eQTM == "Mixed_eQTM"]$ensembl_gene_id)) stop("\nProblem with weird pairs.")

### ... Genes without analysable methylation patterns
methylation_analysis$Analysable <- ! (is.na(methylation_analysis$Subset_Suggested_Mechanism) & methylation_analysis$Suggested_Mechanism == "Confusing")

### ... Non analysable genes will be NAs
non_analysable_genes <- methylation_analysis[Analysable == F]

### ... Analysable genes will be processed
analysable_genes <- methylation_analysis[Analysable == T]

### ... Add info to main table
all_genes_table$Analysable <- T
all_genes_table[ensembl_gene_id %in% non_analysable_genes$ensembl_gene_id]$Analysable <- F

### ... Creating final binary matrix from analysable genes
bm <- matrix(nrow = length(c(wt_genes,analysable_genes$ensembl_gene_id)),
             ncol = ncol(primary_b_imputed),
             dimnames = list(c(wt_genes,analysable_genes$ensembl_gene_id),
                             colnames(primary_b_imputed)))


### ... Binarizing methylation beta values 
for (i in 1:nrow(analysable_genes)) {
  pair_analysis <- analysable_genes[i,]
  gene <- pair_analysis$ensembl_gene_id
  cpgs <- if (is.na(pair_analysis$Subset_Suggested_Mechanism)) unlist(strsplit(pair_analysis$Eligible_CpGs,", ")) else unlist(strsplit(pair_analysis$Subset_CpGs,", "))
  dma <- if (is.na(pair_analysis$Subset_Suggested_Mechanism)) pair_analysis$Sum_CpG_DMA else pair_analysis$Subset_Sum_CpG_DMA
  imputed_cpgs <- primary_b_imputed[cpgs,]
  if (dma == "Tumor_hyper") {
    bm[gene,] <- if (length(cpgs) > 1) colSums(imputed_cpgs > .3) >= length(cpgs)*.25 else imputed_cpgs > .3
  } else if (dma == "Tumor_hypo") {
    bm[gene,] <- if (length(cpgs) > 1) colSums(imputed_cpgs < .3) >= length(cpgs)*.25 else imputed_cpgs < .3
  } else if (dma == "Mixed_DM") {
    hyper_cpgs <- cpg_gene_pairs[ensembl_gene_id == gene & probeID %in% cpgs & DMA == "Tumor_hyper"]$probeID
    hypo_cpgs <- cpg_gene_pairs[ensembl_gene_id == gene & probeID %in% cpgs & DMA == "Tumor_hypo"]$probeID
    hyper_logical <- imputed_cpgs[hyper_cpgs,] > .3
    hypo_logical <- imputed_cpgs[hypo_cpgs,] < .3
    logical_m <- rbind(hyper_logical,hypo_logical)
    bm[gene,] <- colSums(logical_m) >= length(cpgs)*.25
  }
}

### ... Turning to numeric
bm[bm == T] <- 1

### ... Adding screened genes as WT
# bm[non_analysable_genes$ensembl_gene_id,] <- 0
# bm[all_genes_table$ensembl_gene_id[! all_genes_table$ensembl_gene_id %in% analysable_genes$ensembl_gene_id],] <- 0
bm[wt_genes,] <- 0
if (any(is.na(bm))) stop("\nProblem with NAs in binary matrix.")

### ... Adding non DM gene - cpg pairs to methylation analysis table
# if(! all(non_analysable_genes$ensembl_gene_id %in% methylation_analysis$ensembl_gene_id)) stop("\nProblem subsetting data.")
# missing_genes <- all_genes_table$ensembl_gene_id[all_genes_table$ensembl_gene_id %!in% methylation_analysis$ensembl_gene_id]
if (! all(wt_genes %in% rownames(bm))) stop("\nProblem with binary matrix genes.")
# any(wt_genes %in% methylation_analysis$ensembl_gene_id)
add_methylation_analysis <- data.table(matrix(NA, nrow = length(wt_genes), ncol = ncol(methylation_analysis),
                                              dimnames = list(NULL,colnames(methylation_analysis))))
add_methylation_analysis$ensembl_gene_id <- wt_genes
add_methylation_analysis$Analysable <- T

methylation_analysis <- rbind(methylation_analysis,add_methylation_analysis)
methylation_analysis$All_assoc_CpGs <- all_genes_table$All_associated_CpGs[match(methylation_analysis$ensembl_gene_id,
                                                                                 all_genes_table$ensembl_gene_id)]

if (! all(all_genes_table$ensembl_gene_id %in% methylation_analysis$ensembl_gene_id)) stop("\nProblem with WT genes.")



## 4. Summarizing data ----
### ... Samples
sample_table$sample_in_input_met <- sample_table$patient %in% colnames(primary_b_imputed)

### ... Genes 
gene_table$gene_in_input_met <- gene_table$ensembl_gene_id %in% all_genes_table[Analysable == T]$ensembl_gene_id

if (cancer_type %in% suppl_table$Cancer_Type){
  
}



## 5. Saving data ----
fwrite(bm,
       sprintf("%s/002_input_data/%s/Methylation/met_input_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
fwrite(methylation_analysis,
       sprintf("%s/002_input_data/%s/Methylation/met_pair_analysis_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sample_table,
            sprintf("%s/002_input_data/%s/main_sample_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(gene_table,
            sprintf("%s/002_input_data/%s/main_gene_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)
