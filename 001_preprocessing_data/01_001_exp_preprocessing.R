## 0. Setup, libraries, functions ----
### ... Variables
args <- commandArgs(trailingOnly = T)
cancer_type <- args[1]
path <- here::here()
data_path <- file.path(path, "data")

### ... Primary samples code
primary_sample_code <- if (cancer_type != "LAML") 01 else 03

### ... Libraries
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(SummarizedExperiment))

### ... Creating directories
### ... Main for cancer type
if (!file.exists(sprintf("%s/001_preprocessed_data/%s",path,cancer_type))){
  dir.create(sprintf("%s/001_preprocessed_data/%s",path,cancer_type))}
### ... Specific for expression
if (!file.exists(sprintf("%s/001_preprocessed_data/%s/Expression",path,cancer_type))){
  dir.create(sprintf("%s/001_preprocessed_data/%s/Expression",path,cancer_type))}

### ... Functions
### ... Negate in function
"%!in%" <- Negate("%in%")





## 1. Loading data ----
### ... Expression data
genexp_raw_data <- readRDS(
  sprintf("%s/datasets/TCGA_v38/%s/Gene_Expression/%s_TCGA_filtered_gene-expression.RDS",
          data_path,cancer_type,cancer_type))



## 2. Preparing data ----
### ... Adding sample code to SE object (Primary/Normal)
genexp_raw_data$sample_code <- as.numeric(substr(genexp_raw_data$barcode,14,15))

### ... Removing ensembl id version (http://www.ensembl.org/info/genome/stable_ids/index.html)
rownames(genexp_raw_data) <- gsub("\\.\\d*$","",rownames(genexp_raw_data))
genexp_raw_data@rowRanges$ensembl_gene_id <- gsub("\\.\\d*$","",genexp_raw_data@rowRanges$gene_id)

### ... Samples of interest: no FFPE. Primary and normal
if (any(genexp_raw_data$is_ffpe == T)) stop("\nFFPE samples present.")

primary_barcodes <- genexp_raw_data[,genexp_raw_data$sample_code==primary_sample_code]$barcode
if (any(duplicated(substr(primary_barcodes,1,12)))) {stop("\nDuplicated samples in primary.")}

normal_barcodes <- genexp_raw_data[,genexp_raw_data$sample_code>=10 & genexp_raw_data$sample_code<14]$barcode
if (any(duplicated(substr(primary_barcodes,1,12)))) {stop("\nDuplicated samples in normal.")}

### ... Genes of interest: autosomic, protein-coding
if (any(duplicated(genexp_raw_data@rowRanges$ensembl_gene_id))) stop("\nDuplicated genes in raw object.")
autosomic_genes <- rowRanges(genexp_raw_data[!seqnames(rowRanges(genexp_raw_data)) %in% 
                                               c("chrX","chrY","chrM"),])$ensembl_gene_id
coding_genes <- genexp_raw_data@rowRanges$ensembl_gene_id[genexp_raw_data@rowRanges$gene_type == "protein_coding"]



## 3. Modifying data ----
### ... Subsetting matrices: TPM/raw + primary/normal
primary_unstranded_raw_counts <- assay(genexp_raw_data,"unstranded")[intersect(autosomic_genes,coding_genes), 
                                                                     primary_barcodes,drop=F]
normal_unstranded_raw_counts <- assay(genexp_raw_data,"unstranded")[intersect(autosomic_genes,coding_genes),
                                                                    normal_barcodes,drop=F]
primary_tpms <- assay(genexp_raw_data,"tpm_unstrand")[intersect(autosomic_genes,coding_genes),primary_barcodes,drop=F]
normal_tpms <- assay(genexp_raw_data,"tpm_unstrand")[intersect(autosomic_genes,coding_genes),normal_barcodes,drop=F]

### ... Changing column names (sample barcodes to patient barcodes)
colnames(primary_unstranded_raw_counts) <- substr(colnames(primary_unstranded_raw_counts),1,12)
colnames(normal_unstranded_raw_counts) <- substr(colnames(normal_unstranded_raw_counts),1,12)
colnames(primary_tpms) <- substr(colnames(primary_tpms),1,12)
colnames(normal_tpms) <- substr(colnames(normal_tpms),1,12)

### ... Finding genes without expression (all samples = 0)
primary_genes_without_expression <- rownames(primary_unstranded_raw_counts)[which(rowSums(primary_unstranded_raw_counts) == 0)]
normal_genes_without_expression <- rownames(normal_unstranded_raw_counts)[which(rowSums(normal_unstranded_raw_counts) == 0)]

### ... Removing genes without expression
primary_unstranded_raw_counts <- primary_unstranded_raw_counts[which(rowSums(primary_unstranded_raw_counts) != 0),,drop=F]
normal_unstranded_raw_counts <- normal_unstranded_raw_counts[which(rowSums(normal_unstranded_raw_counts) != 0),,drop=F]
primary_tpms <- primary_tpms[which(rowSums(primary_tpms) != 0),,drop=F]
normal_tpms <- normal_tpms[which(rowSums(normal_tpms) != 0),,drop=F]

### ... Normalizing TPMs
primary_tpms <- log2(primary_tpms + 1)
normal_tpms <- log2(normal_tpms + 1)



## 4. Summarizing data ----
### ... Samples
### ... Table of unique samples and characteristics
sample_table <- as.data.table(genexp_raw_data@colData)[,.(patient)] %>% unique()
sample_table$primary_sample_exp <- primary_barcodes[match(sample_table$patient,substr(primary_barcodes,1,12))]
sample_table$normal_sample_exp <- normal_barcodes[match(sample_table$patient,substr(normal_barcodes,1,12))]
if (! all(primary_barcodes %in% sample_table$primary_sample_exp)) stop("\nProblem with primary samples.")
if (! all(normal_barcodes %in% sample_table$normal_sample_exp)) stop("\nProblem with normal samples.")

### ... Genes 
### ... Table of unique genes and characteristics
gene_table <- as.data.table(genexp_raw_data@rowRanges)[,.(ensembl_gene_id,seqnames,gene_type,gene_name,hgnc_id)] %>%
  mutate(autosomic = seqnames %!in% c("chrX","chrY","chrM"),
         protein_coding = gene_type == "protein_coding") %>%
  select(c(ensembl_gene_id,gene_name,hgnc_id,autosomic,protein_coding))
### ... Since TPMs come from raw counts, they will have the same 0 values so 
### ... genes can be counted only once in the summary table
gene_table$gene_in_raw_exp <- genexp_raw_data@rowRanges$ensembl_gene_id%in%gene_table$ensembl_gene_id

gene_table$gene_in_preproc_primary_exp <- gene_table$ensembl_gene_id%in%rownames(primary_tpms)
if (any(primary_genes_without_expression %in% 
        gene_table[gene_in_preproc_primary_exp == T]$ensembl_gene_id)) {stop("\nProblem preprocessing primary samples.")}

gene_table$gene_in_preproc_normal_exp <- gene_table$ensembl_gene_id%in%rownames(normal_tpms)
if (any(normal_genes_without_expression %in% 
        gene_table[gene_in_preproc_normal_exp == T]$ensembl_gene_id)) {stop("\nProblem preprocessing normal samples.")}





## 5. Saving data ----
fwrite(primary_unstranded_raw_counts,
       sprintf("%s/001_preprocessed_data/%s/Expression/expr_rawcounts_primary_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
fwrite(normal_unstranded_raw_counts,
       sprintf("%s/001_preprocessed_data/%s/Expression/expr_rawcounts_normal_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
fwrite(primary_tpms,
       sprintf("%s/001_preprocessed_data/%s/Expression/expr_normtpms_primary_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
fwrite(normal_tpms,
       sprintf("%s/001_preprocessed_data/%s/Expression/expr_normtpms_normal_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
write.table(sample_table,
            sprintf("%s/001_preprocessed_data/%s/Expression/sample_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(gene_table,
            sprintf("%s/001_preprocessed_data/%s/Expression/gene_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)
