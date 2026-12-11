## 0. Setup, libraries, functions ----
### ... Variables
args <- commandArgs(trailingOnly = T)
cancer_type <- args[1]
path <- here::here()

### ... Libraries
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(dplyr))

### ... Creating specific directory
if (!file.exists(sprintf("%s/002_input_data/%s/CNV",path,cancer_type))){
  dir.create(sprintf("%s/002_input_data/%s/CNV",path,cancer_type))}

### ... Functions
### ... Negate in function
"%!in%" <- Negate("%in%")





## 1. Loading data ----
### ... CNV classification, and gene and sample tables
cnv_classif <- as.matrix(fread(
  sprintf("%s/001_preprocessed_data/%s/CNV/cnv_total_copy_number_classification_%s.tsv",path,cancer_type,cancer_type)) %>%
    tibble::column_to_rownames("V1"))

gene_table <- as.data.table(fread(sprintf("%s/002_input_data/%s/main_gene_table_%s.tsv",path,cancer_type,cancer_type)))
sample_table <- as.data.table(fread(sprintf("%s/002_input_data/%s/main_sample_table_%s.tsv",path,cancer_type,cancer_type)))



## 2. Preparing data ----
patients <- sort(colnames(cnv_classif))
genes <- sort(rownames(cnv_classif))



## 3. Modifying data ----
### ... Sorting data
cnv <- cnv_classif[genes,patients]
if (any(is.na(cnv))) stop("\nNA problem.")

### ... Separating gain / loss

### ... Gain
cnv_gain <- cnv
cnv_gain[cnv_gain < 1] <- 0

### ... Loss 
cnv_loss <- cnv
cnv_loss[cnv_loss > -1] <- 0 
cnv_loss[cnv_loss == -1] <- 1



## 4. Summarizing data ----
### ... Samples
sample_table$sample_in_input_cnv <- sample_table$patient %in% patients

### ... Genes 
gene_table$gene_in_input_cnv <- gene_table$ensembl_gene_id %in% genes



## 5. Saving data ----
fwrite(cnv_gain,
       sprintf("%s/002_input_data/%s/CNV/cnv_input_gain_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
fwrite(cnv_loss,
       sprintf("%s/002_input_data/%s/CNV/cnv_input_loss_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
write.table(sample_table,
            sprintf("%s/002_input_data/%s/main_sample_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(gene_table,
            sprintf("%s/002_input_data/%s/main_gene_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)