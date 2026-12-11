## 0. Setup, libraries, functions ----
### ... Variables
args <- commandArgs(trailingOnly = T)
cancer_type <- args[1]
path <- here::here()

### ... Libraries
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(dplyr))

### ... Creating specific directory
if (!file.exists(sprintf("%s/002_input_data/%s/Mutations",path,cancer_type))){
  dir.create(sprintf("%s/002_input_data/%s/Mutations",path,cancer_type))}

### ... Functions
### ... Negate in function
"%!in%" <- Negate("%in%")





## 1. Loading data ----
### ... Oncomatrix, and gene and sample tables
oncomatrix <- as.matrix(fread(sprintf("%s/001_preprocessed_data/%s/Mutations/snv_oncomatrix_%s.tsv",path,cancer_type,cancer_type)) %>%
                          tibble::column_to_rownames("V1"))

gene_table <- as.data.table(fread(sprintf("%s/002_input_data/%s/main_gene_table_%s.tsv",path,cancer_type,cancer_type)))
sample_table <- as.data.table(fread(sprintf("%s/002_input_data/%s/main_sample_table_%s.tsv",path,cancer_type,cancer_type)))



## 2. Preparing data ----
patients <- sort(colnames(oncomatrix))
genes <- sort(rownames(oncomatrix))



## 3. Modifying data ----
### ... Sorting data
oncomatrix <- oncomatrix[genes,patients]
if (any(is.na(oncomatrix))) stop("\nNA problem.")

### ... Binarizing
binary_om <- oncomatrix
binary_om[binary_om > 0 ] <- 1



## 4. Summarizing data ----
### ... Samples
sample_table$sample_in_input_snv <- sample_table$patient %in% patients

### ... Genes 
gene_table$gene_in_input_snv <- gene_table$ensembl_gene_id %in% genes



## 5. Saving data ----
fwrite(binary_om,
       sprintf("%s/002_input_data/%s/Mutations/snv_input_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
write.table(sample_table,
            sprintf("%s/002_input_data/%s/main_sample_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(gene_table,
            sprintf("%s/002_input_data/%s/main_gene_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)