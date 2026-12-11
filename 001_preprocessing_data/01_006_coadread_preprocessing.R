## 0. Setup, libraries, functions ----
### ... Variables
args <- commandArgs(trailingOnly = T)
cancer_type <- "COADREAD"
path <- here::here()

### ... Libraries
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(stringr))

### ... Creating specific directory
if (!file.exists(sprintf("%s/001_preprocessed_data/%s/Expression",path,cancer_type))){
  dir.create(sprintf("%s/001_preprocessed_data/%s/Expression",path,cancer_type))}

fullpath <- sprintf("%s/001_preprocessed_data/%s/Expression",path,cancer_type)





## 1. Loading data ----
### ... COAD Primary and Normal samples raw and TPM counts
rawcounts_primary_coad <- as.matrix(
  fread(sprintf("%s/001_preprocessed_data/COAD/Expression/expr_rawcounts_primary_COAD.tsv",path)) %>%
    dplyr::rename("ENSEMBL" = "V1"))

rawcounts_normal_coad <- as.matrix(
  fread(sprintf("%s/001_preprocessed_data/COAD/Expression/expr_rawcounts_normal_COAD.tsv",path)) %>%
    dplyr::rename("ENSEMBL" = "V1"))

tpms_primary_coad <- as.matrix(
  fread(sprintf("%s/001_preprocessed_data/COAD/Expression/expr_normtpms_primary_COAD.tsv",path)) %>%
    dplyr::rename("ENSEMBL" = "V1"))

cnv_classif_coad <- as.matrix(fread(
  sprintf("%s/001_preprocessed_data/COAD/CNV/cnv_total_copy_number_classification_COAD.tsv",path)) %>%
    dplyr::rename("ENSEMBL" = "V1"))

### ... READ Primary and Normal samples raw and TPM counts
rawcounts_primary_read <- as.matrix(
  fread(sprintf("%s/001_preprocessed_data/READ/Expression/expr_rawcounts_primary_READ.tsv",path)) %>%
    dplyr::rename("ENSEMBL" = "V1"))

rawcounts_normal_read <- as.matrix(
  fread(sprintf("%s/001_preprocessed_data/READ/Expression/expr_rawcounts_normal_READ.tsv",path)) %>%
    dplyr::rename("ENSEMBL" = "V1"))

tpms_primary_read <- as.matrix(
  fread(sprintf("%s/001_preprocessed_data/READ/Expression/expr_normtpms_primary_READ.tsv",path)) %>%
    dplyr::rename("ENSEMBL" = "V1"))

cnv_classif_read <- as.matrix(fread(
  sprintf("%s/001_preprocessed_data/READ/CNV/cnv_total_copy_number_classification_READ.tsv",path)) %>%
    dplyr::rename("ENSEMBL" = "V1"))


## 2. Preparing data ----
rawcounts_primary <- merge(rawcounts_primary_coad, rawcounts_primary_read, all = TRUE) %>% as.data.frame() %>%
  column_to_rownames("ENSEMBL") %>% mutate(across(everything(), ~as.numeric(.)), across(everything(), ~replace_na(.x, 0))) %>%
  as.matrix()

rawcounts_normal <- merge(rawcounts_normal_coad, rawcounts_normal_read, all = TRUE) %>% as.data.frame() %>%
  column_to_rownames("ENSEMBL") %>% mutate(across(everything(), ~as.numeric(.)), across(everything(), ~replace_na(.x, 0))) %>%
  as.matrix()

tpms_primary <- merge(tpms_primary_coad, tpms_primary_read, all = TRUE) %>% as.data.frame() %>%
  column_to_rownames("ENSEMBL") %>% mutate(across(everything(), ~as.numeric(.)), across(everything(), ~replace_na(.x, 0))) %>%
  as.matrix()

cnv_classif <- merge(cnv_classif_coad, cnv_classif_read, all = TRUE) %>% as.data.frame() %>%
  column_to_rownames("ENSEMBL") %>% as.matrix()


## 3. Saving data ----
write.table(rawcounts_primary,
            sprintf("%s/expr_rawcounts_primary_%s.tsv",fullpath,cancer_type), quote = FALSE, sep = '\t', col.names = NA)
write.table(rawcounts_normal,
            sprintf("%s/expr_rawcounts_normal_%s.tsv",fullpath,cancer_type), quote = FALSE, sep = '\t', col.names = NA)
write.table(tpms_primary,
            sprintf("%s/expr_normtpms_primary_%s.tsv",fullpath,cancer_type), quote = FALSE, sep = '\t', col.names = NA)
write.table(cnv_classif,
            sprintf("%s/001_preprocessed_data/%s/CNV/cnv_total_copy_number_classification_%s.tsv",path,cancer_type,cancer_type),
            quote = FALSE, sep = '\t',             col.names = NA)



## 4. Clean environment ----
rm(list = ls())
gc()