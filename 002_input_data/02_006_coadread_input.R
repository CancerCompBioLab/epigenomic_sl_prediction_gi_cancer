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
if (!file.exists(sprintf("%s/002_input_data/%s/",path,cancer_type))){
  dir.create(sprintf("%s/002_input_data/%s/",path,cancer_type))}

fullpath <- sprintf("%s/002_input_data/%s/",path,cancer_type)





## 1. Loading data ----
### ... COAD
met_coad <- as.matrix(
  fread(sprintf("%s/002_input_data/COAD/met_complete_bm_COAD.tsv",path)) %>% dplyr::rename("ENSEMBL" = "V1"))

gain_coad <- as.matrix(
  fread(sprintf("%s/002_input_data/COAD/gain_complete_bm_COAD.tsv",path)) %>% dplyr::rename("ENSEMBL" = "V1"))

loss_coad <- as.matrix(
  fread(sprintf("%s/002_input_data/COAD/loss_complete_bm_COAD.tsv",path)) %>% dplyr::rename("ENSEMBL" = "V1"))

snv_coad <- as.matrix(
  fread(sprintf("%s/002_input_data/COAD/snv_complete_bm_COAD.tsv",path)) %>% dplyr::rename("ENSEMBL" = "V1"))

over_coad <- as.matrix(
  fread(sprintf("%s/002_input_data/COAD/over_complete_bm_COAD.tsv",path)) %>% dplyr::rename("ENSEMBL" = "V1"))

under_coad <- as.matrix(
  fread(sprintf("%s/002_input_data/COAD/under_complete_bm_COAD.tsv",path)) %>% dplyr::rename("ENSEMBL" = "V1"))

pathover_coad <- as.matrix(
  fread(sprintf("%s/002_input_data/COAD/path_over_complete_bm_COAD.tsv",path)) %>% dplyr::rename("ENSEMBL" = "V1"))

pathunder_coad <- as.matrix(
  fread(sprintf("%s/002_input_data/COAD/path_under_complete_bm_COAD.tsv",path)) %>% dplyr::rename("ENSEMBL" = "V1"))

### ... READ Primary and Normal samples raw and TPM counts
met_read <- as.matrix(
  fread(sprintf("%s/002_input_data/READ/met_complete_bm_READ.tsv",path)) %>% dplyr::rename("ENSEMBL" = "V1"))

gain_read <- as.matrix(
  fread(sprintf("%s/002_input_data/READ/gain_complete_bm_READ.tsv",path)) %>% dplyr::rename("ENSEMBL" = "V1"))

loss_read <- as.matrix(
  fread(sprintf("%s/002_input_data/READ/loss_complete_bm_READ.tsv",path)) %>% dplyr::rename("ENSEMBL" = "V1"))

snv_read <- as.matrix(
  fread(sprintf("%s/002_input_data/READ/snv_complete_bm_READ.tsv",path)) %>% dplyr::rename("ENSEMBL" = "V1"))

over_read <- as.matrix(
  fread(sprintf("%s/002_input_data/READ/over_complete_bm_READ.tsv",path)) %>% dplyr::rename("ENSEMBL" = "V1"))

under_read <- as.matrix(
  fread(sprintf("%s/002_input_data/READ/under_complete_bm_READ.tsv",path)) %>% dplyr::rename("ENSEMBL" = "V1"))

pathover_read <- as.matrix(
  fread(sprintf("%s/002_input_data/READ/path_over_complete_bm_READ.tsv",path)) %>% dplyr::rename("ENSEMBL" = "V1"))

pathunder_read <- as.matrix(
  fread(sprintf("%s/002_input_data/READ/path_under_complete_bm_READ.tsv",path)) %>% dplyr::rename("ENSEMBL" = "V1"))



## 2. Preparing data ----
met <- merge(met_coad, met_read, all = TRUE) %>% as.data.frame() %>%
  column_to_rownames("ENSEMBL") %>% mutate(across(everything(), ~as.numeric(.)), across(everything(), ~replace_na(.x, 0))) %>%
  as.matrix()

gain <- merge(gain_coad, gain_read, all = TRUE) %>% as.data.frame() %>%
  column_to_rownames("ENSEMBL") %>% mutate(across(everything(), ~as.numeric(.)), across(everything(), ~replace_na(.x, 0))) %>%
  as.matrix()

loss <- merge(loss_coad, loss_read, all = TRUE) %>% as.data.frame() %>%
  column_to_rownames("ENSEMBL") %>% mutate(across(everything(), ~as.numeric(.)), across(everything(), ~replace_na(.x, 0))) %>%
  as.matrix()

snv <- merge(snv_coad, snv_read, all = TRUE) %>% as.data.frame() %>%
  column_to_rownames("ENSEMBL") %>% mutate(across(everything(), ~as.numeric(.)), across(everything(), ~replace_na(.x, 0))) %>%
  as.matrix()

over <- merge(over_coad, over_read, all = TRUE) %>% as.data.frame() %>%
  column_to_rownames("ENSEMBL") %>% mutate(across(everything(), ~as.numeric(.)), across(everything(), ~replace_na(.x, 0))) %>%
  as.matrix()

under <- merge(under_coad, under_read, all = TRUE) %>% as.data.frame() %>%
  column_to_rownames("ENSEMBL") %>% mutate(across(everything(), ~as.numeric(.)), across(everything(), ~replace_na(.x, 0))) %>%
  as.matrix()

pathover <- merge(pathover_coad, pathover_read, all = TRUE) %>% as.data.frame() %>%
  column_to_rownames("ENSEMBL") %>% mutate(across(everything(), ~as.numeric(.)), across(everything(), ~replace_na(.x, 0))) %>%
  as.matrix()

pathunder <- merge(pathunder_coad, pathunder_read, all = TRUE) %>% as.data.frame() %>%
  column_to_rownames("ENSEMBL") %>% mutate(across(everything(), ~as.numeric(.)), across(everything(), ~replace_na(.x, 0))) %>%
  as.matrix()



## 3. Saving data ----
write.table(met,
            sprintf("%s/met_complete_bm_%s.tsv",fullpath,cancer_type), quote = FALSE, sep = '\t', col.names = NA)
write.table(gain,
            sprintf("%s/gain_complete_bm_%s.tsv",fullpath,cancer_type), quote = FALSE, sep = '\t', col.names = NA)
write.table(loss,
            sprintf("%s/loss_complete_bm_%s.tsv",fullpath,cancer_type), quote = FALSE, sep = '\t', col.names = NA)
write.table(snv,
            sprintf("%s/snv_complete_bm_%s.tsv",fullpath,cancer_type), quote = FALSE, sep = '\t', col.names = NA)
write.table(over,
            sprintf("%s/over_complete_bm_%s.tsv",fullpath,cancer_type), quote = FALSE, sep = '\t', col.names = NA)
write.table(under,
            sprintf("%s/under_complete_bm_%s.tsv",fullpath,cancer_type), quote = FALSE, sep = '\t', col.names = NA)
write.table(pathover,
            sprintf("%s/path_over_complete_bm_%s.tsv",fullpath,cancer_type), quote = FALSE, sep = '\t', col.names = NA)
write.table(pathunder,
            sprintf("%s/path_under_complete_bm_%s.tsv",fullpath,cancer_type), quote = FALSE, sep = '\t', col.names = NA)



## 4. Clean environment ----
rm(list = ls())
gc()