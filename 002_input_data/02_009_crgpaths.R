#!/usr/bin/env Rscript
## 0. Setup, libraries, functions ----
### ... Variables
path <- here::here()

### ... Libraries
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(biomaRt))





## 1. Loading data ----
matchedIDs <- readRDS(sprintf("%s/002_input_data/datafiles/matchedIDs.rds",path))
crgs <- readRDS(sprintf("%s/002_input_data/crgs_dec22.rds",path))

crg_complexes <- readxl::read_xlsx(sprintf("%s/002_input_data/datafiles/crgs/crgs_complexes_2025.xlsx",path)) %>%
  filter(Check == TRUE) %>% filter(Check_trust %in% c("High", "Medium", "Low")) %>%
  unique.data.frame()

genes <- crg_complexes %>% dplyr::select(HGNC_Symbol, Other_gene_names) %>%
  mutate(Other_gene_names = strsplit(Other_gene_names, ", ")) %>% unnest(Other_gene_names) %>% unique.data.frame()

### ... Important check: all CRGs in table
table(crgs$Symbol %in% c(genes$HGNC_Symbol, genes$Other_gene_names))



## 2. Preparing data ----
ensembl_genes <- genes %>% left_join(matchedIDs %>% dplyr::select(-entrez) %>% unique.data.frame(),
                                     by = join_by("HGNC_Symbol" == "Symbol"), relationship = "many-to-many")

ensemblna_genes <- ensembl_genes %>% filter(is.na(Gene)) %>% dplyr::select(-Gene) %>%
  left_join(matchedIDs %>% dplyr::select(-entrez) %>% unique.data.frame(), 
            by = join_by("Other_gene_names" == "Symbol"), relationship = "many-to-many")

ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
ensemblna_genes <- getBM(attributes = c('ensembl_gene_id', 'external_gene_name'), filters = 'hgnc_symbol',
                         mart = ensembl, values = unique(ensemblna_genes$HGNC_Symbol))

### ... Important check: duplicated genes
table(ensemblna_genes$ensembl_gene_id %in% ensembl_genes$Gene)
table(duplicated(ensemblna_genes$external_gene_name))

## WDR82P1 == ENSG00000234629, not ENSG00000285086
ensemblna_genes <- ensemblna_genes %>% filter(ensembl_gene_id != "ENSG00000285086") %>% 
  setNames(c("Gene", "HGNC_Symbol"))

table(duplicated(ensemblna_genes$Gene))

### ... Table with all ENSEMBL genes
crg_complexes_ens <- ensembl_genes %>% dplyr::select(-Gene) %>%
  right_join(ensemblna_genes, relationship = "many-to-many") %>%
  rbind(ensembl_genes %>% filter(!is.na(Gene)), .) %>%
  dplyr::select(-Other_gene_names) %>% unique.data.frame() %>%
  full_join(crg_complexes, relationship = "many-to-many") %>%
  filter(!is.na(Gene)) %>% 
  mutate(across(where(is.character), str_trim)) %>%  unique.data.frame()

rm(ensembl, ensemblna_genes)
gc()



## 3. Genes listed as pathways ----
crgs_paths <- aggregate(crg_complexes_ens$Gene, list(crg_complexes_ens$Complex_function), paste, collapse = ",") %>%
  setNames(c("Set", "Genes")) %>% mutate(Set = str_replace_all(Set, " ", "_"), Set = paste("CRG_", Set, sep = ""))



## 4. Saving data ----
saveRDS(crgs_paths, sprintf("%s/002_input_data/datafiles/crgs/crgs_paths.rds",path))



## 5. Clean environment ----
rm(list = ls())
gc()