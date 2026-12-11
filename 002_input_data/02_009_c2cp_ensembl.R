#!/usr/bin/env Rscript
## 0. Setup, libraries, functions ----
### ... Variables
path <- here::here()

### ... Libraries
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(GSA))





## 1. Loading data ----
matchedIDs <- readRDS(sprintf("%s/002_input_data/datafiles/matchedIDs.rds",path))
c2cp_all <- GSA.read.gmt(sprintf("%s/002_input_data/datafiles/c2.cp.v2023.2.Hs.symbols.gmt",path))



## 2. Preparing data ----
c2cp_genesets <- vector(mode = "list", length = length(c2cp_all$genesets))

for(i in 1:length(c2cp_all$genesets)){
  c2cp_genesets[i] <- paste(c2cp_all$genesets[[i]], collapse=",") }

names(c2cp_genesets) <- c2cp_all$geneset.names

c2cp_set <- do.call(rbind, c2cp_genesets) %>% as.data.frame() %>% setNames("Genes") %>% tibble::rownames_to_column("Set")
# c2cp_set <- c2cp_set %>% filter(str_detect(Set, c("REACTOME_|KEGG_|BIOCARTA_|PID_|WIKIPATHWAYS_")))



## 3. Replacing IDs ----
for (i in 1:nrow(c2cp_set)) {
  c2cp_set[i,2] <- inner_join(matchedIDs, unlist(strsplit(c2cp_set[i,2], ",")) %>% as.data.frame() %>% setNames("Symbol")) %>%
    pull("Gene") %>% str_c(collapse = ',') }



## 4. Saving data ----
saveRDS(c2cp_set, sprintf("%s/002_input_data/datafiles/c2cp_set.rds",path))



## 5. Clean environment ----
rm(list = ls())
gc()