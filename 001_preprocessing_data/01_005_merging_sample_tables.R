## 0. Setup, libraries, functions ----
### ... Variables
args <- commandArgs(trailingOnly = T)
cancer_type <- args[1]
path <- here::here()

### ... Libraries
library(dplyr)

### ... Creating directories
### ... Main for cancer type
if (!file.exists(sprintf("%s/002_input_data/%s",path,cancer_type))){
  dir.create(sprintf("%s/002_input_data/%s",path,cancer_type))}





## 1. Loading data ----
### ... Expression, CNV, mutation and methylation sample and gene data
sample_table_exp <- read.delim(sprintf("%s/001_preprocessed_data/%s/Expression/sample_table_%s.tsv",path,cancer_type,cancer_type))
gene_table_exp <- read.delim(sprintf("%s/001_preprocessed_data/%s/Expression/gene_table_%s.tsv",path,cancer_type,cancer_type))

sample_table_cnv <- read.delim(sprintf("%s/001_preprocessed_data/%s/CNV/sample_table_%s.tsv",path,cancer_type,cancer_type))
gene_table_cnv <- read.delim(sprintf("%s/001_preprocessed_data/%s/CNV/gene_table_%s.tsv",path,cancer_type,cancer_type))

sample_table_snv <- read.delim(sprintf("%s/001_preprocessed_data/%s/Mutations/sample_table_%s.tsv",path,cancer_type,cancer_type))
gene_table_snv <- read.delim(sprintf("%s/001_preprocessed_data/%s/Mutations/gene_table_%s.tsv",path,cancer_type,cancer_type))

met_exists <- file.exists(sprintf("%s/001_preprocessed_data/%s/Methylation/sample_table_%s.tsv",path,cancer_type,cancer_type))
if(met_exists){
  sample_table_met <- read.delim(sprintf("%s/001_preprocessed_data/%s/Methylation/sample_table_%s.tsv",path,cancer_type,cancer_type))
  gene_table_met <- read.delim(sprintf("%s/001_preprocessed_data/%s/Methylation/gene_table_%s.tsv",path,cancer_type,cancer_type))
}
# 
# tcga_sample_type_codes <- as.data.table(read.delim(sprintf("%s/data/datasets/TCGA_v38/sample_type_codes.tsv",
#                                                            gsub("/projects/SynthLeth","",path))))



## 2. Preparing data ----

## 3. Modifying data ----
### ... Gene table
gene_table <- full_join(gene_table_exp,gene_table_cnv)
gene_table <- full_join(gene_table,gene_table_snv)
if(met_exists){
  gene_table <- full_join(gene_table,gene_table_met)
}

### ... Sample table 
sample_table <- full_join(sample_table_exp,sample_table_cnv)
sample_table <- full_join(sample_table,sample_table_snv)
if(met_exists){
  sample_table <- full_join(sample_table,sample_table_met)
}



## 4. Summarizing data ----

# sample_table$primary_sample_expression_type <- tcga_sample_type_codes$Definition[match(as.numeric(substr(sample_table$primary_sample_expression,14,15)),tcga_sample_type_codes$Code)]
# sample_table$normal_sample_expression_type <- tcga_sample_type_codes$Definition[match(as.numeric(substr(sample_table$normal_sample_expression,14,15)),tcga_sample_type_codes$Code)]



## 5. Saving data ----
write.table(gene_table,
            sprintf("%s/002_input_data/%s/main_gene_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sample_table,
            sprintf("%s/002_input_data/%s/main_sample_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 
# 
# 
# 
# 
# if (normal_samples > 0) {
#   useful_tables[["gene_summary"]] <- data.table(
#     'N input genes' = dim(data)[1],
#     'Genes in X, Y, M' = sum(dtr2 == FALSE),
#     'Clean genes (w/o non-autosomic)' = 
#       sum(data@rowRanges@seqnames%!in%c("chrM", "chrX", "chrY")),
#     'Of which protein-coding' = 
#       sum(data@rowRanges[data@rowRanges@seqnames%!in%c("chrM", "chrX", "chrY")]$gene_type 
#           == "protein_coding"),
#     'With available data in primary samples' = dim(expr_rawcounts)[1],
#     'Of which CRGs' =  table(
#       hs_crgs %in% gsub("\\.\\d*", "", rownames(expr_normcounts)))[[2]],
#     'With available data in normal samples' = dim(expr_normal_normcounts)[1],
#     'Of which CRGs' = table(
#       hs_crgs %in% gsub("\\.\\d*", "", rownames(expr_normal_normcounts)))[[2]])
# } else {
#   useful_tables[["gene_summary"]] <- data.table(
#     'N input genes' = dim(data)[1],
#     'Genes in X, Y, M' = sum(dtr2 == FALSE),
#     'Clean genes (w/o non-autosomic)' = 
#       sum(data@rowRanges@seqnames%!in%c("chrM", "chrX", "chrY")),
#     'Of which protein-coding' = 
#       sum(data@rowRanges[data@rowRanges@seqnames%!in%c("chrM", "chrX", "chrY")]$gene_type 
#           == "protein_coding"),
#     'With available data in primary samples' = dim(expr_rawcounts)[1],
#     'Of which CRGs' =  table(
#       hs_crgs %in% gsub("\\.\\d*", "", rownames(expr_normcounts)))[[2]],
#     'With available data in normal samples' = NA_integer_,
#     'Of which CRGs' = NA_integer_)
# }
# 
# 
# useful_tables[["sample_summary"]] <- data.table(
#   'Input samples' = dim(data)[2],
#   'Normal samples' = sum(dtc_normal),
#   'Primary samples' = sum(dtc_primary))
# 
# 
# 
# saveRDS(useful_tables,
#         paste(fullpath_preproc, "expr_summary_", cancer_type, ".rds", sep = ""))
# 
# 
# ###############################################cnv
# 
# useful_tables <- list()
# useful_tables[["samples_summary"]] <- data.table('Input samples' = initial_patients,
#                                                  'Removed samples' = length(unique(removed.barcodes$Patient)),
#                                                  'Final samples' = length(unique(barcodes$Patient)))
# gene_summary <- 
#   data.table('N input genes' = length(unique(cnv$clean.gene_id)),
#              'Genes in chr X, Y, M' = nonautosomic_genes,
#              'Clean genes (w/o non-autosomic)' = left_genes,
#              'Of which protein-coding' = of_which_protein_coding,
#              'Of wich with NAs in all samples copy-number data' = with_nas,
#              'Final genes in CNV data' = length(unique(clean.cnv$clean.gene_id)))
# useful_tables[["gene_summary"]] <- gene_summary
# 
# 
# ###############################################mut
# useful_tables <- list()
# useful_tables[["raw_maf_summary"]] <- maf@summary
# 
# ##########################################meth
# ### ... Summary table 450k array
# df_450_info <- data.frame('N input samples' = length(unique(data_450$patient)),
#                           'N primary samples' = length(unique(primary_data_450$patient)),
#                           'N normal samples' = length(unique(normal_patients_450)),
#                           'Primary input probes' = nrow(imputed_primary.met_450$raw_beta),
#                           'Primary imputed probes' = ncol(imputed_primary.met_450$beta),
#                           'Normal input probes' = nrow(imputed_normal.met_450$raw_beta),
#                           'Normal imputed probes' = ncol(imputed_normal.met_450$beta))
# 
