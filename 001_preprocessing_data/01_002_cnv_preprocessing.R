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
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(ComplexHeatmap))
suppressPackageStartupMessages(library(SummarizedExperiment))

### ... Creating specific directory
if (!file.exists(sprintf("%s/001_preprocessed_data/%s/CNV",path,cancer_type))){
  dir.create(sprintf("%s/001_preprocessed_data/%s/CNV",path,cancer_type))}

### ... Functions
### ... Negate in function
"%!in%" <- Negate("%in%")





## 1. Loading data ----
### ... Copy number data, expression data summary, matched TCGA IDs
cnv_raw_data <- readRDS(sprintf("%s/datasets/TCGA_v38/%s/CNV/%s_TCGA_filtered_gene-level-cnv.RDS",
                                data_path,cancer_type,cancer_type))

genexp_gene_table <- as.data.table(read.delim(sprintf("%s/001_preprocessed_data/%s/Expression/gene_table_%s.tsv",
                                                      path,cancer_type,cancer_type)))

tcga_sample_details <- read.delim(sprintf("%s/datasets/TCGA_v38/%s/CNV/%s_TCGA_raw_gene-level-cnv_details.txt",
                                          data_path,cancer_type,cancer_type))



## 2. Preparing data ----

### ... Matching sample barcodes by unique sample.submitter_id
if (any(duplicated(tcga_sample_details$sample.submitter_id))) {stop("\nsample.submitter_id is not unique.")}
cnv_raw_data$cases <- tcga_sample_details$cases[match(cnv_raw_data$barcode,tcga_sample_details$sample.submitter_id)]

### ... Adding sample barcodes to SE object (Primary/Normal)
cnv_raw_data$Primary_Barcode <- str_extract(cnv_raw_data$cases, "TCGA-.{2}-.{4}-0[1-9][A-Z].{12}")
cnv_raw_data$primary_sample_code <- as.numeric(substr(cnv_raw_data$Primary_Barcode,14,15))

cnv_raw_data$Normal_Barcode <- str_extract(cnv_raw_data$cases, "TCGA-.{2}-.{4}-1[0-4][A-Z].{12}")
cnv_raw_data$normal_sample_code <- as.numeric(substr(cnv_raw_data$Normal_Barcode,14,15))

if (any(cnv_raw_data$normal_sample_code > 14)) stop("\nThere is a problem with normal sample codes.")

### ... Removing ensembl id version (http://www.ensembl.org/info/genome/stable_ids/index.html)
rownames(cnv_raw_data) <- gsub("\\.\\d*$","",rownames(cnv_raw_data))
cnv_raw_data@rowRanges$ensembl_gene_id <- gsub("\\.\\d*$","",cnv_raw_data@rowRanges$gene_id)

### ... Samples of interest: no FFPE
if (any(cnv_raw_data$is_ffpe == T)) stop("FFPE samples present.")

### ... Since CNV processing involves comparing primary and normal samples,
### ... patients are selected for subsetting based on their unique paired sample barcodes
sample_barcodes <- cnv_raw_data[,cnv_raw_data$primary_sample_code == primary_sample_code]$barcode
if (any(duplicated(substr(sample_barcodes,1,12)))) {stop("\nDuplicated samples in primary.")}

### ... Genes of interest: autosomic, protein-coding, in expression data
if (! all(rownames(cnv_raw_data) %in% genexp_gene_table$ensembl_gene_id)) stop("Not all genes are found in expression data.")
if (any(duplicated(cnv_raw_data@rowRanges$ensembl_gene_id))) stop("\nDuplicated genes in raw object.")

autosomic_genes <- rownames(cnv_raw_data)[rownames(cnv_raw_data) %in% genexp_gene_table[autosomic == T]$ensembl_gene_id]
coding_genes <- rownames(cnv_raw_data)[rownames(cnv_raw_data) %in% genexp_gene_table[protein_coding == T]$ensembl_gene_id]



## 3. Modifying data ----

### ... Subsetting matrices
copy_number <- assay(cnv_raw_data,"copy_number")[intersect(autosomic_genes,coding_genes),sample_barcodes]

### ... Removing non-complete genes (any samples = NA)
incomplete_genes <- rownames(copy_number)[which(rowSums(is.na(copy_number)) > 0)]
copy_number <- copy_number[rowSums(!is.na(copy_number)) == ncol(copy_number),]

### ... Changing column names (sample barcodes to patient barcodes)
colnames(copy_number) <- substr(colnames(copy_number),1,12)

### ... Classifying genes based on allele count
copy_number_classification <- copy_number
copy_number_classification[copy_number_classification < 2] <- -1
copy_number_classification[copy_number_classification == 2] <- 0
copy_number_classification[copy_number_classification > 2] <- 1



## 4. Summarizing data ----
genexp_gene_table$Chr <- as.data.frame(rowRanges(cnv_raw_data))$seqnames[match(genexp_gene_table$ensembl_gene_id,
                                                                               gsub("\\.\\d*$","",cnv_raw_data@rowRanges$gene_id))]

### ... Summarizing occurrences
# any(rowSums(copy_number_classification == 1) == ncol(copy_number_classification))
# t <- apply(copy_number_classification,2,paste0,collapse="_")
# print(table(t))


### ... Plotting copy number by chromosomes
genes_1_to_3 <- rownames(copy_number_classification)[rownames(copy_number_classification) %in% 
                                                       genexp_gene_table[Chr %in% c("chr1","chr2","chr3")]$ensembl_gene_id]
genes_4_to_6 <- rownames(copy_number_classification)[rownames(copy_number_classification) %in% 
                                                       genexp_gene_table[Chr %in% c("chr4","chr5","chr6")]$ensembl_gene_id]
genes_7_to_10 <- rownames(copy_number_classification)[rownames(copy_number_classification) %in% 
                                                        genexp_gene_table[Chr %in% c("chr7","chr8","chr9","chr10")]$ensembl_gene_id]
genes_11_to_15 <- rownames(copy_number_classification)[rownames(copy_number_classification) %in% 
                                                         genexp_gene_table[Chr %in% c("chr11","chr12","chr13","chr14","chr15")]$ensembl_gene_id]
genes_16_to_20 <- rownames(copy_number_classification)[rownames(copy_number_classification) %in% 
                                                         genexp_gene_table[Chr %in% c("chr16","chr17","chr18","chr19","chr20")]$ensembl_gene_id]
chr_gene_list <- list("1-3" = genes_1_to_3, "4-6" = genes_4_to_6, "7-10" = genes_7_to_10, "11-15" = genes_11_to_15, "16-20" = genes_16_to_20)

for(n in seq_along(chr_gene_list)){
  hm <- Heatmap(copy_number_classification[chr_gene_list[[n]],],
          cluster_rows = FALSE, cluster_columns = FALSE,
          use_raster = TRUE,
          show_row_names = FALSE,show_column_names = FALSE,
          row_title="Genes",column_title="Patients")
  png(sprintf("%s/001_preprocessed_data/%s/CNV/heatmap_copy-number_chr-%s_%s.png",path,cancer_type,names(chr_gene_list)[n],cancer_type),
      width = 4000, height = 2000,res = 200)
  draw(hm)
  dev.off()
}
  
  

### ... Samples
### ... Table of unique samples and characteristics
sample_table <- as.data.table(cnv_raw_data@colData)[,.(patient)] %>%
  unique()

sample_table$primary_sample_cnv <- cnv_raw_data$Primary_Barcode[match(sample_table$patient,substr(cnv_raw_data$Primary_Barcode,1,12))]
sample_table$normal_sample_cnv <- cnv_raw_data$Normal_Barcode[match(sample_table$patient,substr(cnv_raw_data$Normal_Barcode,1,12))]

if (! all(cnv_raw_data$Primary_Barcode %in% sample_table$primary_sample_cnv)) stop("Problem with primary samples.")
if (! all(cnv_raw_data$Normal_Barcode %in% sample_table$normal_sample_cnv)) stop("Problem with normal samples.")

### ... Genes 
### ... Table of unique genes and characteristics
### ... Subsetting gene table from expression since all cnv genes are contained there
gene_table <- genexp_gene_table[ensembl_gene_id %in% 
                                  cnv_raw_data@rowRanges$ensembl_gene_id][,.(ensembl_gene_id,gene_name,hgnc_id,autosomic,protein_coding)]

gene_table$gene_in_raw_cnv <- gene_table$ensembl_gene_id %in% cnv_raw_data@rowRanges$ensembl_gene_id
gene_table$gene_in_preproc_cnv <- gene_table$ensembl_gene_id %in% rownames(copy_number)

if (! all(sort(rownames(copy_number)) == sort(gene_table[gene_in_preproc_cnv == T]$ensembl_gene_id))) stop("\nProblem preprocessing primary sample genes.")
if (! all(sort(cnv_raw_data@rowRanges$ensembl_gene_id) == gene_table$ensembl_gene_id)) stop("\nProblem preprocessing primary sample genes.")
if (any(incomplete_genes %in% gene_table[gene_in_preproc_cnv == T]$ensembl_gene_id)) stop("\nProblem preprocessing primary samples.")



## 5. Saving data ----
fwrite(copy_number,
       sprintf("%s/001_preprocessed_data/%s/CNV/cnv_total_copy_number_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
fwrite(copy_number_classification,
       sprintf("%s/001_preprocessed_data/%s/CNV/cnv_total_copy_number_classification_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
write.table(sample_table,
            sprintf("%s/001_preprocessed_data/%s/CNV/sample_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(gene_table,
            sprintf("%s/001_preprocessed_data/%s/CNV/gene_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)