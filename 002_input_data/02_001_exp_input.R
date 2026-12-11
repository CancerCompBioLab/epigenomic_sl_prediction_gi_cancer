## 0. Setup, libraries, functions ----
### ... Variables
args <- commandArgs(trailingOnly = T)
cancer_type <- args[1]
path <- here::here()

### ... Libraries
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(MatrixGenerics))
suppressPackageStartupMessages(library(heatmap3))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(ggplot2))

### ... Creating specific directory
if (!file.exists(sprintf("%s/002_input_data/%s/Expression",path,cancer_type))){
  dir.create(sprintf("%s/002_input_data/%s/Expression",path,cancer_type))}

### ... Functions
### ... Negate in function
"%!in%" <- Negate("%in%")





## 1. Loading data ----
### ... Primary samples normalized TPMs, CNV classification, and gene and sample tables
tpms <- as.matrix(
  fread(sprintf("%s/001_preprocessed_data/%s/Expression/expr_normtpms_primary_%s.tsv",path,cancer_type,cancer_type)) %>%
    tibble::column_to_rownames("V1"))

cnv_classif <- as.matrix(fread(
  sprintf("%s/001_preprocessed_data/%s/CNV/cnv_total_copy_number_classification_%s.tsv",path,cancer_type,cancer_type)) %>%
    tibble::column_to_rownames("V1"))

gene_table <- as.data.table(fread(sprintf("%s/002_input_data/%s/main_gene_table_%s.tsv",path,cancer_type,cancer_type)))
sample_table <- as.data.table(fread(sprintf("%s/002_input_data/%s/main_sample_table_%s.tsv",path,cancer_type,cancer_type)))



## 2. Preparing data ----
patients <- sort(intersect(colnames(tpms),colnames(cnv_classif)))
genes <- sort(intersect(rownames(tpms),rownames(cnv_classif)))

### ... Creating expression matrix of genes/samples with 2 copies ("diploid")
diploid_samples_tpms <- tpms[genes,patients]
diploid_samples_tpms[cnv_classif[genes,patients] != 0] <- NA



## 3. Modifying data ----
### ... Subsetting data
sorted_tpms <- tpms[genes,patients]
sorted_cnvs <- cnv_classif[genes,patients]

if (any(is.na(sorted_tpms)) | any(is.na(sorted_cnvs))) stop("\nNA problem.")

### ... Mean and SD of normalized TPMs of samples with 2 copies of that gene
### ... represent the baseline expression
mean_expression <- rowMeans(diploid_samples_tpms, na.rm = TRUE)
sd_expression <- rowSds(diploid_samples_tpms, na.rm = TRUE)
diploid_expression <- rbind(mean_expression,sd_expression)

if (any(genes %!in% colnames(diploid_expression))) stop("\nSome gene is missing a diploid reference.")

### ... Over / Under expressed genes will be 2x the SD over / under the mean

### ... Overexpression
tpm_limit_over <- diploid_expression["mean_expression",] + diploid_expression["sd_expression",]*2
tpm_limit_over <- sorted_tpms > tpm_limit_over
tpm_limit_over[tpm_limit_over == TRUE] <- 1

### ... Underexpression 
tpm_limit_under <- diploid_expression["mean_expression",] - diploid_expression["sd_expression",]*2
tpm_limit_under <- sorted_tpms < tpm_limit_under
tpm_limit_under[tpm_limit_under == TRUE] <- 1



## 4. Summarizing data ----
### ... Samples
sample_table$sample_in_input_exp <- sample_table$patient %in% patients

### ... Genes 
gene_table$gene_in_input_exp <- gene_table$ensembl_gene_id %in% genes

### ... Boxplot of expression distribution across cnv categories
diploid <- data.table(Exp = sorted_tpms[sorted_cnvs == 0], CNV="Diploid")
amp <- data.table(Exp = sorted_tpms[sorted_cnvs == 1], CNV="Amplification")
del <- data.table(Exp = sorted_tpms[sorted_cnvs == -1], CNV="Deletion")

boxplot_exp_cnv <- ggplot(bind_rows(diploid,amp,del) %>%
                            mutate(CNV = factor(CNV, levels = c("Amplification","Diploid","Deletion"))),
                          aes(x = CNV, y = Exp))+
  geom_boxplot()+
  ggpubr::stat_compare_means(comparisons = list(c("Diploid", "Amplification"), 
                                                c("Diploid", "Deletion"),
                                                c("Amplification", "Deletion")), 
                             method = "wilcox.test") +
  theme_bw()



## 5. Saving data ----
fwrite(tpm_limit_under,
       sprintf("%s/002_input_data/%s/Expression/exp_input_under_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
fwrite(tpm_limit_over,
       sprintf("%s/002_input_data/%s/Expression/exp_input_over_%s.tsv",path,cancer_type,cancer_type),
       sep = "\t", quote = FALSE, row.names = TRUE)
write.table(sample_table,
            sprintf("%s/002_input_data/%s/main_sample_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(gene_table,
            sprintf("%s/002_input_data/%s/main_gene_table_%s.tsv",path,cancer_type,cancer_type),
            sep = "\t", quote = FALSE, row.names = FALSE)

ggsave(sprintf("%s/002_input_data/%s/boxplot_exp_cnv_%s.png",path,cancer_type,cancer_type),
       boxplot_exp_cnv,
       height=6,width=6)
