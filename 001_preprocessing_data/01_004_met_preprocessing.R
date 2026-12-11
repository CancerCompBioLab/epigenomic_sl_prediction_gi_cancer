## 0. Setup, libraries, functions ----
### ... Variables
args <- commandArgs(trailingOnly = T)
cancer_type <- args[1]
array <- args[2]
path <- here::here()
data_path <- file.path(path, "data")

### ... Primary samples code
primary_sample_code <- if (cancer_type != "LAML") 01 else 03

### ... Libraries
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(SummarizedExperiment))
suppressPackageStartupMessages(library(parallel))
suppressPackageStartupMessages(library(dplyr))

### ... Creating specific directory
if (!file.exists(sprintf("%s/001_preprocessed_data/%s/Methylation",path,cancer_type))){
  dir.create(sprintf("%s/001_preprocessed_data/%s/Methylation",path,cancer_type))}

### ... Functions
### ... Negate in function
"%!in%" <- Negate("%in%")

### ... Methylation data imputation function
impute_met <- function(met){
  # bvals_met <- assay(met)
  bvals_met <- met
  ### ... Function to transform beta values to m values, from lumi package (https://rdrr.io/bioc/lumi/src/R/methylation_preprocessing.R#sym-beta2m)
  # convert beta-value to m-value
  beta2m <- function(beta) {
    m <- log2(beta/(1-beta))
    return(m)
  }
  ### ... Removing cpgs with + 50% missing values
  clean.bvals_met <- bvals_met[!rowSums(is.na(bvals_met))>(dim(bvals_met)[2]/2),]
  ### ... KNN imputation
  b_dataMethUsed2 <- impute::impute.knn(as.matrix(clean.bvals_met))
  b_dataMethUsed <- as.data.frame(t(b_dataMethUsed2$data))
  ### ... Imputed values of 0 are set to the mean value
  ### ... How many patients with values of 0 per CpG
  zero <- as.data.frame(colSums(b_dataMethUsed==0))
  data <- b_dataMethUsed
  data[data == 0] <- NA
  zero$CpG <- rownames(zero)
  CpGs <- zero[zero$`colSums(b_dataMethUsed == 0)` >0, ]
  im <- data[, colnames(data) %in% CpGs$CpG]
  data <- data.frame(im)
  if(ncol(data)!=0){
    for(i in 1:ncol(data)){
      data[is.na(data[,i]), i] <- mean(data[,i], na.rm = TRUE)
    }
    b_dataMeth <- b_dataMethUsed[,! colnames(b_dataMethUsed) %in% CpGs$CpG]
    b_DNAmet <- cbind(b_dataMeth, data)
  }else{
    b_DNAmet <- b_dataMethUsed
  }
  m_DNAmet <- data.frame(lapply(b_DNAmet,beta2m))
  rownames(m_DNAmet) <- rownames(b_DNAmet)
  return(list(beta=b_DNAmet,
              m=m_DNAmet))
}





## 1. Loading data ----
### ... Methylation data, Primary samples normalized TPMs, CpGs annotation, expression data summary
met_se <- readRDS(sprintf("/%s/datasets/TCGA_v38/%s/Methylation/%s/%s_TCGA_filtered_met%s.RDS",
                              data_path,cancer_type,array,cancer_type,array))

tpms <- as.matrix(read.delim(
  sprintf("%s/001_preprocessed_data/%s/Expression/expr_normtpms_primary_%s.tsv",path,cancer_type,cancer_type),
  row.names=1,header=T,check.names=FALSE))

cpg_annotation <- as.data.table(fread(sprintf("%s/001_preprocessed_data/Probes/annotated_CpGs.tsv",path)))

genexp_gene_table <- as.data.table(read.delim(sprintf("%s/001_preprocessed_data/%s/Expression/gene_table_%s.tsv",
                                                      path,cancer_type,cancer_type)))



## 2. Preparing data ----
### ... Adding sample code to SE object (Primary/Normal)
met_se$sample_code <- as.numeric(substr(met_se$barcode,14,15))

### ... Samples of interest: no FFPE. Primary and normal
if (any(met_se$is_ffpe == T)) stop("\nFFPE samples present.")

primary_barcodes <- met_se[,met_se$sample_code == primary_sample_code]$barcode
normal_barcodes <- met_se[,met_se$sample_code >= 10 & met_se$sample_code < 14]$barcode

if(length(normal_barcodes)==0) {
  # stop("No normal samples in methylation data.")
  message("No normal samples in methylation data.")
  quit(save = "no", status = 0)
  }
if (any(duplicated(substr(primary_barcodes,1,12)))) stop("\nDuplicated samples in primary.")
if (any(duplicated(substr(normal_barcodes,1,12)))) stop("\nDuplicated samples in normal.")

### ... CpGs of interest: no SNV, no cross-reactive, canonical transcripts, distance to TSS <=2000
actual_cpgs <- unique(cpg_annotation[cpg_snv == F & cross_reactive_cpg == F]$probeID)
eligible_cpgs <- unique(cpg_annotation[Transcript_is_canonical == 1 & abs(distToTSS) <= 2000]$probeID)

### ... Genes of interest: included in expression data table, autosomic, protein-coding
cpg_annotation$ensembl_gene_id <- genexp_gene_table$ensembl_gene_id[match(cpg_annotation$geneNames,genexp_gene_table$gene_name)]
annotated_genes <- unique(cpg_annotation[probeID %in% intersect(actual_cpgs,eligible_cpgs)]$ensembl_gene_id)
autosomic_genes <- annotated_genes[annotated_genes %in% genexp_gene_table[autosomic == T]$ensembl_gene_id]
coding_genes <- annotated_genes[annotated_genes %in% genexp_gene_table[protein_coding == T]$ensembl_gene_id]



## 3. Modifying data ----
### ... Subsetting matrices: primary and normal
primary_beta_raw <- assay(met_se)[,primary_barcodes]
normal_beta_raw <- assay(met_se)[,normal_barcodes]

### ... Imputing values (returns B and M matrices)
primary_beta_imputed <- impute_met(primary_beta_raw)
primary_m_imputed <- t(primary_beta_imputed$m)
primary_b_imputed <- t(primary_beta_imputed$beta)

normal_beta_imputed <- impute_met(normal_beta_raw)
normal_m_imputed <- t(normal_beta_imputed$m)
normal_b_imputed <- t(normal_beta_imputed$beta)

### ... Changing column names (sample barcodes to patient barcodes)
colnames(primary_beta_raw) <- substr(colnames(primary_beta_raw),1,12)
colnames(primary_m_imputed) <- substr(colnames(primary_m_imputed),1,12)
colnames(primary_b_imputed) <- substr(colnames(primary_b_imputed),1,12)

colnames(normal_beta_raw) <- substr(colnames(normal_beta_raw),1,12)
colnames(normal_m_imputed) <- substr(colnames(normal_m_imputed),1,12)
colnames(normal_b_imputed) <- substr(colnames(normal_b_imputed),1,12)

### ... Calculating statistics for beta imputed values in both primary and normal matrices
primary_statistics <- rbind(rowMeans(primary_b_imputed),
                            rowMedians(primary_b_imputed),
                            rowSds(primary_b_imputed),
                            rowMins(primary_b_imputed),
                            rowMaxs(primary_b_imputed),
                            rowSums(primary_b_imputed<0.3),
                            rowSums(primary_b_imputed>0.3),
                            rowSums(primary_b_imputed<0.5),
                            rowSums(primary_b_imputed>0.5))

primary_statistics <- as.data.table(t(primary_statistics),keep.rownames = T) 
colnames(primary_statistics) <- c("CpG","Mean_P","Median_P","SD_P","Min_P","Max_P","N_under03_P","N_over03_P",
                                  "N_under05_P","N_over05_P")

normal_statistics <- rbind(rowMeans(normal_b_imputed),
                           rowMedians(normal_b_imputed),
                           rowSds(normal_b_imputed),
                           rowMins(normal_b_imputed),
                           rowMaxs(normal_b_imputed),
                           rowSums(normal_b_imputed<0.3),
                           rowSums(normal_b_imputed>0.3),
                           rowSums(normal_b_imputed<0.5),
                           rowSums(normal_b_imputed>0.5))

normal_statistics <- as.data.table(t(normal_statistics),keep.rownames = T)
colnames(normal_statistics) <- c("CpG","Mean_N","Median_N","SD_N","Min_N","Max_N","N_under03_N","N_over03_N",
                                 "N_under05_N","N_over05_N")

### ... Matching gene expression - methylation patients
sorted_tpms <- tpms[,intersect(colnames(tpms),colnames(primary_m_imputed))]
sorted_ms <- primary_m_imputed[,intersect(colnames(tpms),colnames(primary_m_imputed))]

### ... Calculating eQTM (cpg - gene)
cpg_gene_pairs <- cpg_annotation[cpg_snv == F & cross_reactive_cpg == F & abs(distToTSS) <= 2000 & 
                                   Transcript_is_canonical == 1 & probeID %in% rownames(primary_m_imputed) &
                                   probeID %in% rownames(normal_m_imputed) & 
                                   ensembl_gene_id %in% intersect(autosomic_genes,coding_genes) & 
                                   ensembl_gene_id %in% rownames(tpms)]

### ... For parallelization, cpg-gene pairs are divided into different chunks
eqtm <- mclapply(1:nrow(cpg_gene_pairs), function(i) {
  pair <- cpg_gene_pairs[i, ]
  model <- glm(sorted_tpms[pair$ensembl_gene_id,] ~ sorted_ms[pair$probeID,])
  summary <- summary(model)
  return(data.table(eQTM_estimate = summary$coefficients[2,"Estimate"], 
                    eQTM_pval = summary$coefficients[2,"Pr(>|t|)"]))
}, mc.cores = 4)

eqtm <- bind_rows(eqtm)

cpg_gene_pairs <- cbind(cpg_gene_pairs,eqtm)
cpg_gene_pairs$eQTM_FDR <- p.adjust(cpg_gene_pairs$eQTM_pval,method = "BH")
cpg_gene_pairs[cpg_gene_pairs$eQTM_estimate == 0,]$eQTM_pval <- 1
cpg_gene_pairs[cpg_gene_pairs$eQTM_estimate == 0,]$eQTM_FDR <- 1


### ... Adding statistical information
if (! all(cpg_gene_pairs$probeID %in% primary_statistics$CpG)) stop("\nEligible CpGs not found in primary beta values.")
if (! all(cpg_gene_pairs$probeID %in% normal_statistics$CpG)) stop("\nEligible CpGs not found in normal beta values.")

cpg_gene_pairs <- left_join(cpg_gene_pairs,primary_statistics,
                            by = c("probeID" = "CpG"))

cpg_gene_pairs$N_samples_P <- length(primary_barcodes)
cpg_gene_pairs$PC_under03_P <- cpg_gene_pairs$N_under03_P*100/cpg_gene_pairs$N_samples_P
cpg_gene_pairs$PC_over03_P <- cpg_gene_pairs$N_over03_P*100/cpg_gene_pairs$N_samples_P

cpg_gene_pairs <- left_join(cpg_gene_pairs,normal_statistics,
                            by = c("probeID" = "CpG"))

cpg_gene_pairs$N_samples_N <- length(normal_barcodes)
cpg_gene_pairs$PC_under03_N <- cpg_gene_pairs$N_under03_N*100/cpg_gene_pairs$N_samples_N
cpg_gene_pairs$PC_over03_N <- cpg_gene_pairs$N_over03_N*100/cpg_gene_pairs$N_samples_N

### ... Calculating DMA comparing number of samples under / over 0.3
cpg_gene_pairs$DMA <- ifelse(cpg_gene_pairs$PC_under03_N >= 80 & cpg_gene_pairs$PC_over03_P >= 2,"Tumor_hyper",
                             ifelse(cpg_gene_pairs$PC_over03_N >= 80 & cpg_gene_pairs$PC_under03_P >= 2,"Tumor_hypo",
                                    "No_DM"))

if (any(is.na(cpg_gene_pairs$DMA))) stop("\nNAs in DMA.")



## 4. Summarizing data ----
### ... Samples
### ... Table of unique samples and characteristics
sample_table <- data.table(patient = unique(met_se$patient))
sample_table$primary_sample_met <- primary_barcodes[match(sample_table$patient,substr(primary_barcodes,1,12))]
sample_table$normal_sample_met <- normal_barcodes[match(sample_table$patient,substr(normal_barcodes,1,12))]

if (! all(primary_barcodes %in% sample_table$primary_sample_met)) stop("Problem with primary samples.")
if (! all(normal_barcodes %in% sample_table$normal_sample_met)) stop("Problem with normal samples.")

### ... Genes 
### ... Table of unique genes and characteristics
gene_table <- data.table(ensembl_gene_id = cpg_annotation$ensembl_gene_id,
                         gene_name=cpg_annotation$geneNames)

gene_table <- unique(gene_table)

if (any(duplicated(gene_table$ensembl_gene_id)) | any(duplicated(gene_table$gene_name))) stop("\nProblem with matching gene names - ensembl ids in cpg annotation.")
if (! all(gene_table$ensembl_gene_id %in% genexp_gene_table$ensembl_gene_id)) stop("\nNot all cpg annotated genes in expression. Is it a problem?")

gene_table <- cbind(gene_table,genexp_gene_table[,.(hgnc_id,autosomic,protein_coding)][match(gene_table$ensembl_gene_id,
                                                                                             genexp_gene_table$ensembl_gene_id)])

if (! all(annotated_genes %in% gene_table$ensembl_gene_id)) stop("\nProblem with preprocessing genes.")
if (any(autosomic_genes %in% gene_table[autosomic == F]$ensembl_gene_id)) stop("\nProblem with autosomic genes.")
if (any(coding_genes %in% gene_table[protein_coding == F]$ensembl_gene_id)) stop("\nProblem with protein coding genes.")

gene_table$gene_in_cpg_annotation <- gene_table$ensembl_gene_id %in% cpg_annotation$ensembl_gene_id
gene_table$gene_in_preproc_met <- gene_table$ensembl_gene_id %in% cpg_gene_pairs$ensembl_gene_id

if (! all(sort(unique(cpg_gene_pairs$ensembl_gene_id)) == sort(gene_table[gene_in_preproc_met == T]$ensembl_gene_id))) stop("\nProblem preprocessing primary sample genes.")



## 5. Saving data ----
fwrite(primary_beta_raw,
       sprintf("%s/001_preprocessed_data/%s/Methylation/met_rawB_primary_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
fwrite(primary_b_imputed,
       sprintf("%s/001_preprocessed_data/%s/Methylation/met_impB_primary_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
fwrite(primary_m_imputed,
       sprintf("%s/001_preprocessed_data/%s/Methylation/met_impM_primary_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
fwrite(normal_beta_raw,
       sprintf("%s/001_preprocessed_data/%s/Methylation/met_rawB_normal_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
fwrite(normal_b_imputed,
       sprintf("%s/001_preprocessed_data/%s/Methylation/met_impB_normal_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
fwrite(normal_m_imputed,
       sprintf("%s/001_preprocessed_data/%s/Methylation/met_impM_normal_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
fwrite(cpg_gene_pairs,
       sprintf("%s/001_preprocessed_data/%s/Methylation/met_pairs_annotated_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sample_table,
            sprintf("%s/001_preprocessed_data/%s/Methylation/sample_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(gene_table,
            sprintf("%s/001_preprocessed_data/%s/Methylation/gene_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)